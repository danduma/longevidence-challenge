"""Perturb only held-out amplitudes and check that fitted coordinates stay fixed."""
from pathlib import Path
import subprocess
import sys

import gemmi
import numpy as np

from reflections import FREE, ROOT


def fit(entry, changed, cycles=3):
    parent = ROOT / "isolation" / f"{entry}-{'changed' if changed else 'original'}"
    parent.mkdir(parents=True, exist_ok=True)
    filename = f"../../sources/{entry}-sf.cif.gz"
    if changed:
        doc = gemmi.cif.read(str(parent / filename))
        table = doc.sole_block().find("_refln.", ["status", "F_meas_au"])
        for row in table:
            if row[0] == "f" and row[1] not in ("?", "."):
                row[1] = str(2.0 * float(row[1]))
        filename = "stress.cif"
        doc.write_file(str(parent / filename))
    cmd = [sys.executable, "-B", "../../work_only.py", "--hklin", filename,
           "--model", f"../../sources/{entry}.cif", "--monlib", "../../monlib",
           "--free", str(FREE[entry]), "--labin", "FP,SIGFP,FreeR_flag", "--source", "xray",
           "--use_in_est", "work", "--ncycle", str(cycles), "--hydrogen", "no", "-o", "fit"]
    with (parent / "run.log").open("w") as log:
        subprocess.run(cmd, cwd=parent, stdout=log, stderr=subprocess.STDOUT, check=True)
    s = gemmi.read_structure(str(parent / "fit.mmcif"))
    return np.array([(*a.pos.tolist(), a.b_iso) for c in s[0] for r in c for a in r])


def main():
    for entry in FREE:
        a, b = fit(entry, False), fit(entry, True)
        delta = np.max(np.abs(a-b), axis=0)
        print(entry, delta, flush=True)
        assert np.max(delta[:3]) <= 0.0001 and delta[3] <= 0.001


if __name__ == "__main__":
    main()
