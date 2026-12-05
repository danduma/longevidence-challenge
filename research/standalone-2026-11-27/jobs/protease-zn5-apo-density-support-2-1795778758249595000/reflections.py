"""Read deposited observations and validate refinement outputs by Miller index."""
import math
from collections import Counter
from pathlib import Path

import gemmi
import numpy as np

ROOT = Path(__file__).resolve().parent
FREE = {"11cr": 1, "11ce": 0}


def observations(entry):
    path = ROOT / "sources" / f"{entry}-sf.cif.gz"
    block = gemmi.cif.read(str(path)).sole_block()
    columns = ["index_h", "index_k", "index_l", "status", "pdbx_r_free_flag",
               "F_meas_au", "F_meas_sigma_au"]
    observed = {}
    for h, k, l, status, flag, amp, sigma in block.find("_refln.", columns):
        if amp in ("?", "."):
            continue
        key = (int(h), int(k), int(l))
        assert key not in observed and status in ("f", "o")
        assert (status == "f") == (int(flag) == FREE[entry])
        assert float(sigma) > 0
        observed[key] = (float(amp), float(sigma), int(flag))
    return observed


def audit(entry, file, cutoff=None):
    mtz = gemmi.read_mtz_file(str(file))
    raw = observations(entry)
    expected = {hkl for hkl in raw if cutoff is None or mtz.cell.calculate_d(hkl) >= cutoff}
    indexes = [mtz.column_with_label(k).idx for k in ("FP", "SIGFP", "FREE")]
    seen = {}
    scales = []
    for row in mtz.array:
        if np.isfinite(row[indexes[0]]):
            key = tuple(int(x) for x in row[:3])
            assert key not in seen and key in raw
            amplitude, sigma, flag = raw[key]
            observed, uncertainty, assigned = map(float, row[indexes])
            assert assigned == flag and uncertainty > 0
            scale = uncertainty / sigma
            assert math.isclose(observed, amplitude * scale, rel_tol=2e-6, abs_tol=1e-6)
            scales.append(scale)
            seen[key] = flag
    assert expected == seen.keys(), (len(expected-seen.keys()), len(seen.keys()-expected))
    assert max(scales) / min(scales) < 1.000002
    return dict(Counter("free" if f == FREE[entry] else "work" for f in seen.values()))
