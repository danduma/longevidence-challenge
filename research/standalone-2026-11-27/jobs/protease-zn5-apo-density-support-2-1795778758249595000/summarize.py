"""Measure shell coverage, crystal contacts and paired fit on fixed reflections."""
from itertools import combinations
import json
import re

import gemmi
import numpy as np

from analysis import BACKBONE, DONORS, RUNS, SITE, STARTS, model, residue, xyz
from reflections import FREE, ROOT, audit, observations


def rounded(x):
    return round(float(x), 6)


def shell_data(entry, cutoff):
    s = model(entry)
    raw = observations(entry)
    # The native numbers are rounded labels; use the last observed spacing at native resolution.
    cutoff = cutoff or min(s.cell.calculate_d(h) for h in raw)
    edges = (float("inf"), 8, 6, 5, 4.3, 3.9, 3.57, cutoff)
    edges = sorted({d for d in edges if d >= cutoff} | {cutoff}, reverse=True)
    spacegroup = gemmi.find_spacegroup_by_name(s.spacegroup_hm)
    possible = gemmi.make_miller_array(s.cell, spacegroup, cutoff - 1e-7)
    possible_d = s.cell.calculate_d_array(possible)
    rows = []
    for high, low in zip(edges[:-1], edges[1:]):
        selected = [v for h, v in raw.items() if low - 1e-9 <= s.cell.calculate_d(h) < high - 1e-9]
        n_possible = int(np.sum((possible_d >= low - 1e-9) & (possible_d < high - 1e-9)))
        if n_possible:
            rows.append({"d_high": None if not np.isfinite(high) else high, "d_low": rounded(low),
                         "unique_possible": n_possible, "measured": len(selected),
                         "free": sum(v[2] == FREE[entry] for v in selected),
                         "completeness": rounded(len(selected)/n_possible),
                         "mean_F_over_sigma": rounded(np.mean([v[0]/v[1] for v in selected]))})
    return rows


def metal_distances(s):
    return [rounded(np.linalg.norm(xyz(residue(s, a), x)-xyz(residue(s, b), y)))
            for (a, x), (b, y) in combinations(DONORS, 2) if a != b]


def polar_atoms(s):
    return {(r.seqid.num, a.name): (r, a) for r in s[0]["A"] for a in r
            if r.entity_type == gemmi.EntityType.Polymer and a.name not in BACKBONE
            and a.element.name in ("O", "N", "S")}


def matched_controls():
    apo, holo = model("11cr"), model("11ce")
    data = [polar_atoms(s) for s in (apo, holo)]
    sites = [np.array([xyz(residue(s, n), a) for n, a in DONORS]) for s in (apo, holo)]
    shared = sorted(data[0].keys() & data[1].keys())
    kept = [key for key in shared if all(np.min(np.linalg.norm(p - np.asarray(d[key][1].pos.tolist()), axis=1)) >= 8
                                        for p, d in zip(sites, data))]
    target = np.array([metal_distances(s)[-1] for s in (apo, holo)])
    candidates = []
    for a, b in combinations(kept, 2):
        if abs(a[0]-b[0]) < 2:
            continue
        distances = np.array([d[a][1].pos.dist(d[b][1].pos) for d in data])
        if not 2.5 <= distances[0] <= 6.5:
            continue
        b_offset = [abs((d[a][1].b_iso + d[b][1].b_iso)/2 -
                        np.mean([residue(s, n)[atom][0].b_iso for n, atom in DONORS]))
                    for s, d in zip((apo, holo), data)]
        # Prespecified match uses only apo distance and site-relative ordering proxies.
        cost = abs(distances[0]-target[0]) + sum(b_offset)/40
        candidates.append((cost, a, b, distances, b_offset))
    selected = []
    used = set()
    for _, a, b, d, delta in sorted(candidates, key=lambda x: x[:3]):
        if {a[0], b[0]} & used:
            continue
        selected.append({"atoms": [a, b], "distances": list(map(rounded, d)),
                         "mean_B_offset": list(map(rounded, delta))})
        used.update((a[0], b[0]))
        if len(selected) == 3:
            break
    return selected


def nearest_symmetry(s, keys):
    s.setup_cell_images()
    results = {}
    for num, atom in keys:
        reference = residue(s, num)[atom][0].pos
        distance, partner, symmetry = min(
            (im.dist(), f"{r.name}{r.seqid.num}:{a.name}", im.symmetry_code())
            for r in s[0]["A"] if r.entity_type == gemmi.EntityType.Polymer
            for a in r if not a.element.is_hydrogen
            for im in [s.cell.find_nearest_image(reference, a.pos, gemmi.Asu.Different)])
        results[f"{num}:{atom}"] = [rounded(distance), partner, symmetry]
    return results


def work_map(mtz, entry, label):
    # Exclude free and unmeasured observations from map interpolation as well.
    keep = np.isfinite(mtz.column_with_label("FP").array) & (mtz.column_with_label("FREE").array != FREE[entry])
    only_work = mtz.filtered(keep)
    phase = {"DELFWT": "PHDELWT", "FWT_nofill": "PHWT_nofill"}[label]
    grid = only_work.transform_f_phi_to_map(label, phase, sample_rate=4)
    grid.normalize()
    return grid


def calc_fit(entry, path, mtz):
    text = (path / "run.log").read_text()
    six = [float(x) for x in re.findall(r"B_aniso= <gemmi.SMat33d\(([^)]+)\)>", text)[-1].split(",")]
    b11, b22, b33, b12, b13, b23 = six
    matrix = np.array([[b11,b12,b13],[b12,b22,b23],[b13,b23,b33]])
    hkls = mtz.array[:, :3].astype(np.int32)
    sel = (mtz.column_with_label("FREE").array == FREE[entry]) & np.isfinite(mtz.column_with_label("FP").array)
    hkl = hkls[sel]
    s = hkl @ mtz.cell.frac.mat.array
    k = np.exp(-np.einsum("ni,ij,nj->n", s, matrix, s)/4)
    raw = observations(entry)
    original = np.array([raw[tuple(h)][0] for h in hkl])
    original_sigma = np.array([raw[tuple(h)][1] for h in hkl])
    rescale = original_sigma / mtz.column_with_label("SIGFP").array[sel]
    calc = mtz.column_with_label("FC").array[sel] * k * rescale
    loss = np.abs(original - calc)
    r = loss.sum()/original.sum()
    published = float(re.findall(r"Rfree = ([0-9.]+)", text)[-1])
    assert abs(r-published) < 0.00007, (path, r, published)
    return hkl, mtz.cell.calculate_d_array(hkl), original, loss


def pair(reference, trial):
    h, d, fo, loss0 = reference
    h1, _, fo1, loss1 = trial
    assert np.array_equal(h, h1) and np.array_equal(fo, fo1)
    diff = loss1 - loss0
    rng = np.random.default_rng(547)
    numer = np.zeros(6000)
    denom = np.zeros_like(numer)
    # Equal-count resolution strata, sampling paired losses with replacement.
    for bin_rows in np.array_split(np.argsort(d), 6):
        boot = rng.choice(bin_rows, size=(len(numer), len(bin_rows)), replace=True)
        numer += diff[boot].sum(axis=1)
        denom += fo[boot].sum(axis=1)
    return [rounded(diff.sum()/fo.sum()), *map(rounded, np.quantile(numer/denom, [0.025, 0.975]))]


def distal(s):
    return np.array([a.pos.tolist() for n in SITE for a in residue(s, n) if a.name not in BACKBONE])


def sample_site(grid, coords):
    return [rounded(np.mean(grid.interpolate_position_array(a))) for a in np.split(coords, [4,9])]


def clashes(s):
    values = []
    polymer = [(r.seqid.num, a.pos.tolist()) for r in s[0]["A"]
               if r.entity_type == gemmi.EntityType.Polymer for a in r if not a.element.is_hydrogen]
    numbers = np.array([n for n, _ in polymer])
    coords = np.array([p for _, p in polymer])
    for n, distal_coords in zip(SITE, np.split(distal(s), [4,9])):
        delta = distal_coords[:, None, :] - coords[numbers != n][None, :, :]
        values.append(rounded(np.min(np.linalg.norm(delta, axis=2))))
    return values


def region_points(parent):
    starts = [distal(gemmi.read_structure(str(parent / f"main-{start}" / "start.cif"))) for start in STARTS]
    center = np.concatenate(starts)
    offsets = np.array([(x,y,z) for x in (-0.7,0,0.7) for y in (-0.7,0,0.7) for z in (-0.7,0,0.7)
                        if x*x+y*y+z*z <= 1.0])
    return np.unique(np.round((center[:, None, :] + offsets).reshape(-1,3), decimals=2), axis=0)


def comparison(spec, control_rows, run_root="work_runs"):
    entry, mode, cutoff = spec
    parent = ROOT / run_root / f"{entry}-{mode}"
    audit(entry, parent / "omit" / "fit.mtz", cutoff)
    omitted = gemmi.read_mtz_file(str(parent / "omit" / "fit.mtz"))
    omit_grid = work_map(omitted, entry, "DELFWT")
    retained_path = parent / "protein_omit_Zn_retained" / "fit.mtz"
    retained_grid = None
    if retained_path.exists():
        audit(entry, retained_path, cutoff)
        retained_grid = work_map(gemmi.read_mtz_file(str(retained_path)), entry, "DELFWT")
    points = region_points(parent)
    deposited = model(entry)
    deposited_xyz = distal(deposited)
    metrics, fits = {}, {}
    for folder in sorted(parent.iterdir()):
        if folder.name in ("omit", "control_omit", "protein_omit_Zn_retained") or not (folder / "fit.mtz").exists():
            continue
        mtz = gemmi.read_mtz_file(str(folder / "fit.mtz"))
        audit(entry, folder / "fit.mtz", cutoff)
        s = gemmi.read_structure(str(folder / "fit.mmcif"))
        p = distal(s)
        resid = work_map(mtz, entry, "DELFWT")
        local = resid.interpolate_position_array(points)
        density = work_map(mtz, entry, "FWT_nofill")
        starting = gemmi.read_structure(str(folder / "start.cif"))
        row = {"start_nearest_heavy_contacts": clashes(starting),
               "final_nearest_heavy_contacts": clashes(s),
               "start_omit_sigma_by_residue": sample_site(omit_grid, distal(starting)),
               "omit_sigma_by_residue": sample_site(omit_grid, p),
               "residual_sigma_by_residue": sample_site(resid, p),
               "residual_at_deposited_atoms_by_residue": sample_site(resid, deposited_xyz),
               "map_sigma_by_residue": sample_site(density, p),
               "residual_rms_sigma_fixed_region": rounded(np.sqrt(np.mean(local**2))),
               "residual_peak_abs_sigma_fixed_region": rounded(np.max(np.abs(local))),
               "donor_distances_angstrom": metal_distances(s),
               "distal_rms_from_deposited_angstrom": [rounded(np.sqrt(np.mean(np.sum((x-y)**2, axis=1))))
                    for x,y in zip(np.split(p,[4,9]), np.split(deposited_xyz,[4,9]))]}
        if retained_grid is not None:
            row["omit_sigma_Zn_retained_by_residue"] = sample_site(retained_grid, p)
        if entry == "11ce":
            zinc = residue(s, 301)["ZN"][0]
            row["zinc_occ_B"] = [rounded(zinc.occ), rounded(zinc.b_iso)]
            row["zinc_donor_distances"] = [rounded(zinc.pos.dist(residue(s, n)[a][0].pos)) for n,a in DONORS]
        metrics[folder.name] = row
        fits[folder.name] = calc_fit(entry, folder, mtz)
    for name, fit in fits.items():
        setting = name.split("-")[0]
        ref = f"{setting}-deposited"
        if ref in fits:
            metrics[name]["delta_R_vs_same_setting_deposited_ci95"] = pair(fits[ref], fit)
        if "main-deposited" in fits:
            metrics[name]["delta_R_vs_main_deposited_ci95"] = pair(fits["main-deposited"], fit)
    control_fit = parent / "control_omit" / "fit.mtz"
    audit(entry, control_fit, cutoff)
    control_map = work_map(gemmi.read_mtz_file(str(control_fit)), entry, "DELFWT")
    control_density = [[rounded(control_map.interpolate_value(residue(deposited, n)[a][0].pos))
                        for n, a in row["atoms"]] for row in control_rows]
    return {"shells": shell_data(entry, cutoff), "fits": metrics, "control_omit_sigma": control_density}


def summarize():
    controls = matched_controls()
    keys = list(DONORS) + [tuple(x) for row in controls for x in row["atoms"]]
    return {"controls": controls,
            "deposited_donor_distances": {entry: metal_distances(model(entry)) for entry in FREE},
            "nearest_deposited_symmetry_contact": {entry: nearest_symmetry(model(entry), keys) for entry in FREE},
            "datasets": {f"{spec[0]}-{spec[1]}": comparison(spec, controls) for spec in RUNS}}


if __name__ == "__main__":
    print(json.dumps(summarize(), indent=2))
