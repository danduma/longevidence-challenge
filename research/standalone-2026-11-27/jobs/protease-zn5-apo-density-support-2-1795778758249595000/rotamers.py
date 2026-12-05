"""Use one sterically screened canonical chi1 alternative per residue."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import math

import gemmi
import numpy as np

from analysis import BACKBONE, RUNS, SITE, model, refine, residue, restore, rotate, unit, xyz
from reflections import ROOT


def choose(background, number, deposited):
    r = residue(background, number)
    names = [a.name for a in r if a.name not in BACKBONE]
    pos = {name: xyz(r, name) for name in names}
    n, ca, cb = (xyz(r, name) for name in ("N", "CA", "CB"))
    axis1 = unit(cb-ca)
    obstacles = np.array([a.pos.tolist() for other in background[0]["A"]
                          if other.seqid.num != number and other.entity_type == gemmi.EntityType.Polymer
                          for a in other if a.pos.dist(r["CB"][0].pos) < 10
                          and not a.element.is_hydrogen])
    chi1 = gemmi.calculate_dihedral(*(gemmi.Position(*v) for v in (n, ca, cb, pos["CG"])))
    closest = min((60, -60, 180), key=lambda x: abs(math.remainder(math.radians(x)-chi1, 2*math.pi)))
    candidates = []
    for target in (60, -60, 180):
        if target == closest:
            continue
        angle = math.remainder(math.radians(target)-chi1, 2*math.pi)
        p1 = {name: rotate(p, cb, axis1, angle) for name,p in pos.items()}
        calculated = gemmi.calculate_dihedral(*(gemmi.Position(*v) for v in (n,ca,cb,p1["CG"])))
        assert abs(math.remainder(calculated-math.radians(target), 2*math.pi)) < 1e-5
        for step in (0, -60, 60, -120, 120, 180):
            cg = p1["CG"]
            axis2 = unit(cg-cb)
            p2 = np.array([rotate(p1[name], cg, axis2, math.radians(step)) for name in names])
            distances = np.linalg.norm(p2[:, None, :] - obstacles[None, :, :], axis=2)
            # Rank by geometry alone, without using the maps or held-out data.
            penalty = np.sum(np.maximum(0, 2.7-distances)**2)
            candidates.append((penalty, abs(step), abs(angle), target, step, p2))
    penalty, _, _, target, step, coords = min(candidates, key=lambda r:r[:5])
    for name, p in zip(names,coords):
        r[name][0].pos = gemmi.Position(*p)
    return target,step,float(penalty)


def run(spec, number):
    entry, mode, cutoff = spec
    parent = ROOT / "work_runs" / f"{entry}-{mode}"
    background = gemmi.read_structure(str(parent / "omit" / "fit.mmcif"))
    deposited = model(entry)
    restore(background, deposited, deposited, "deposited")
    geometry = choose(background, number, deposited)
    if entry == "11ce":
        background[0]["A"].add_residue(residue(deposited, 301).clone())
    folder = refine(*spec, f"main-rotamer{number}", background)
    (folder / "steric_selection.txt").write_text(f"canonical chi1, chi2 offset, overlap penalty: {geometry}\n")
    print(folder.relative_to(ROOT), geometry, flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(run, spec, number) for spec in RUNS for number in SITE]
        for job in jobs:
            job.result()
