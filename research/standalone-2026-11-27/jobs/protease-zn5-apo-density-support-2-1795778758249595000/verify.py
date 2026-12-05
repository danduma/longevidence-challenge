"""Verify cached metrics and independently re-refine decisive apo and holo pairs."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json

import gemmi
import numpy as np

from analysis import RUNS, alternative, omit_run
from reflections import FREE, ROOT, audit
from summarize import calc_fit, pair, region_points, summarize, work_map

REPLAY = "verification_runs"


def compare_outputs(spec, starts, expected):
    omit_dir = omit_run(spec, REPLAY)
    with ThreadPoolExecutor(max_workers=2) as pool:
        folders = list(pool.map(lambda start: alternative(spec, start, "main", REPLAY), starts))
    entry = spec[0]
    omitted = gemmi.read_mtz_file(str(omit_dir / "fit.mtz"))
    flags = omitted.column_with_label("FREE").array
    amp = omitted.column_with_label("FP").array
    grid = omitted.filtered((flags != FREE[entry]) & np.isfinite(amp)).transform_f_phi_to_map(
        "DELFWT", "PHDELWT", sample_rate=4)
    grid.normalize()
    fit = []
    distances = []
    residual_rms = []
    points = region_points(ROOT / "work_runs" / f"{spec[0]}-{spec[1]}")
    omit_values = []
    atom_groups = {75: ("CG", "CD", "OE1", "OE2"), 107: ("CG", "ND1", "CD2", "CE1", "NE2"),
                   111: ("CG", "ND1", "CD2", "CE1", "NE2")}
    for folder in folders:
        s = gemmi.read_structure(str(folder / "fit.mmcif"))
        chain = {r.seqid.num: r for r in s[0]["A"]}
        distances.append(chain[107]["NE2"][0].pos.dist(chain[111]["NE2"][0].pos))
        density = [np.mean([grid.interpolate_value(chain[num][name][0].pos) for name in names])
                   for num, names in atom_groups.items()]
        np.testing.assert_allclose(density, expected[folder.name]["omit_sigma_by_residue"], atol=0.025)
        assert abs(distances[-1] - expected[folder.name]["donor_distances_angstrom"][-1]) < 0.015
        omit_values.append(density)
        mtz = gemmi.read_mtz_file(str(folder / "fit.mtz"))
        fit.append(calc_fit(entry, folder, mtz))
        local = work_map(mtz, entry, "DELFWT").interpolate_position_array(points)
        rms = float(np.sqrt(np.mean(local**2)))
        assert abs(rms - expected[folder.name]["residual_rms_sigma_fixed_region"]) < 0.015
        residual_rms.append(rms)
    delta = pair(*fit)
    np.testing.assert_allclose(delta, expected[folders[-1].name]["delta_R_vs_same_setting_deposited_ci95"],
                               atol=0.00012)
    return distances, delta, np.asarray(omit_values), residual_rms


def main():
    for row in (ROOT / "inputs.sha256").read_text().splitlines():
        expected, name = row.split(maxsplit=1)
        with (ROOT / name).open("rb") as handle:
            assert hashlib.file_digest(handle, "sha256").hexdigest() == expected, name

    for entry, counts in {"11cr": {"work": 4088, "free": 453},
                          "11ce": {"work": 5094, "free": 280}}.items():
        path = ROOT / "baseline" / entry / "fit.mtz"
        assert audit(entry, path) == counts

    saved = json.loads((ROOT / "results.json").read_text())
    fresh = json.loads(json.dumps(summarize()))
    assert fresh == saved
    datasets = saved["datasets"]
    assert [len(d["fits"]) for d in datasets.values()] == [31, 41, 41]
    apo = datasets["11cr-common"]["fits"]
    holo = datasets["11ce-native"]["fits"]
    dep = apo["main-deposited"]
    for i, num in enumerate((75, 107, 111)):
        rotamer = apo[f"main-rotamer{num}"]
        assert rotamer["start_nearest_heavy_contacts"][i] > 2.1
        assert dep["omit_sigma_by_residue"][i] - rotamer["omit_sigma_by_residue"][i] > 1.5
    assert apo["main-rotamer111"]["residual_rms_sigma_fixed_region"] < dep["residual_rms_sigma_fixed_region"]
    assert abs(dep["residual_rms_sigma_fixed_region"] -
               apo["main-only107_flip"]["residual_rms_sigma_fixed_region"]) < 0.01

    distances, interval, density, residual = compare_outputs(RUNS[0], ("deposited", "only107_flip"), apo)
    assert distances[1]-distances[0] > 0.35 and interval[1] < 0 < interval[2]
    assert np.max(np.abs(density[1]-density[0])) < 0.02
    assert abs(residual[1] - residual[0]) < 0.01
    print("Apo replay, His donor distances, local residual RMS and paired R-free interval",
          distances, residual, interval, flush=True)
    distances, interval, density, residual = compare_outputs(RUNS[2], ("deposited", "only111_flip"), holo)
    assert distances[1]-distances[0] > 0.70 and interval[1] < 0 < interval[2]
    assert np.max(np.abs(density[1]-density[0])) < 0.1
    print("Native holo replay, His donor distances, local residual RMS and paired R-free interval",
          distances, residual, interval)


if __name__ == "__main__":
    main()
