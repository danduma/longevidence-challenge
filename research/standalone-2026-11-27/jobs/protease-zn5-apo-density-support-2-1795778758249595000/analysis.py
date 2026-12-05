"""Generate site-omitted and equal-complexity Zn5 refinement jobs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import math
import subprocess
import sys

import gemmi
import numpy as np

from reflections import ROOT, FREE, audit

SITE = (75, 107, 111)
BACKBONE = {"N", "CA", "C", "O", "CB", "OXT"}
RUNS = (("11cr", "common", 3.57), ("11ce", "common", 3.57), ("11ce", "native", None))
STARTS = ("deposited", "transplant", "chi1_plus", "chi1_minus", "distal_flip")
SINGLE = ("only75_flip", "only107_flip", "only111_flip")
DONORS = ((75, "OE1"), (75, "OE2"), (107, "NE2"), (111, "NE2"))


def model(entry):
    return gemmi.read_structure(str(ROOT / "sources" / f"{entry}.cif"))


def residue(s, number):
    return next(r for r in s[0]["A"] if r.seqid.num == number)


def xyz(r, atom):
    return np.array(r[atom][0].pos.tolist())


def unit(v):
    return v / np.linalg.norm(v)


def frame(r):
    origin = xyz(r, "CA")
    x = unit(xyz(r, "CB") - origin)
    y = xyz(r, "N") - origin
    y = unit(y - np.dot(y, x) * x)
    return origin, np.array([x, y, np.cross(x, y)])


def rotate(v, origin, axis, angle):
    v = v - origin
    return origin + v * math.cos(angle) + np.cross(axis, v) * math.sin(angle) + axis * np.dot(axis, v) * (1-math.cos(angle))


def omit(s):
    s.connections.clear()
    for number in SITE:
        r = residue(s, number)
        for i in reversed(range(len(r))):
            if r[i].name not in BACKBONE:
                del r[i]
    for i in reversed(range(len(s[0]["A"]))):
        if s[0]["A"][i].name == "ZN":
            del s[0]["A"][i]


def restore(s, source, other, start):
    for number in SITE:
        target = residue(s, number)
        current = start
        if start.startswith("only"):
            current = "distal_flip" if int(start.removeprefix("only").split("_")[0]) == number else "deposited"
        donor = residue(other if current == "transplant" else source, number)
        from_center, from_axes = frame(donor)
        to_center, to_axes = frame(target)
        for atom in donor:
            if atom.name in BACKBONE:
                continue
            p = np.array(atom.pos.tolist())
            if current.startswith("chi1"):
                center = xyz(donor, "CA")
                axis = unit(xyz(donor, "CB") - center)
                sign = 1 if current.endswith("plus") else -1
                p = rotate(p, center, axis, sign * 2 * math.pi / 3)
            elif current == "distal_flip":
                pivot = "CD" if number == 75 else "CG"
                fixed = {"CG", "CD"} if number == 75 else {"CG"}
                if atom.name not in fixed:
                    center = xyz(donor, pivot)
                    previous = xyz(donor, "CG" if number == 75 else "CB")
                    p = rotate(p, center, unit(center-previous), math.pi)
            new = atom.clone()
            new.pos = gemmi.Position(*(to_center + (p - from_center) @ from_axes.T @ to_axes))
            new.b_iso = target["CB"][0].b_iso
            target.add_atom(new)


def refine(entry, mode, cutoff, label, structure, extra=(), ncycle=12, run_root="work_runs"):
    folder = ROOT / run_root / f"{entry}-{mode}" / label
    folder.mkdir(parents=True, exist_ok=True)
    structure.make_mmcif_document().write_file(str(folder / "start.cif"))
    cmd = [sys.executable, "-B", "../../../work_only.py",
           "--hklin", f"../../../sources/{entry}-sf.cif.gz", "--model", "start.cif",
           "--monlib", "../../../monlib", "--free", str(FREE[entry]), "--labin",
           "FP,SIGFP,FreeR_flag", "--source", "xray", "--use_in_est", "work",
           "--hydrogen", "no", "--ncycle", str(ncycle), "-o", "fit", *extra]
    if cutoff:
        cmd.extend(["--d_min", str(cutoff)])
    with (folder / "run.log").open("w") as log:
        subprocess.run(cmd, cwd=folder, stdout=log, stderr=subprocess.STDOUT, check=True)
    audit(entry, folder / "fit.mtz", cutoff)
    return folder


def omit_run(spec, run_root="work_runs"):
    entry, mode, cutoff = spec
    structure = model(entry)
    omit(structure)
    return refine(*spec, "omit", structure, run_root=run_root)


def alternative(spec, start, setting, run_root="work_runs"):
    entry, mode, cutoff = spec
    deposited = model(entry)
    other = model("11ce" if entry == "11cr" else "11cr")
    if setting == "deposited_background":
        background = deposited.clone()
        omit(background)
    else:
        path = ROOT / run_root / f"{entry}-{mode}" / "omit" / "fit.mmcif"
        background = gemmi.read_structure(str(path))
    restore(background, deposited, other, start)
    extra = []
    if setting in ("tight", "loose", "weak_geometry"):
        # Servalcat weight multiplies the diffraction target.
        extra.extend(["--weight", {"tight": "0.1", "loose": "3", "weak_geometry": "90"}[setting], "--no_weight_adjust"])
    if entry == "11ce":
        z = residue(deposited, 301).clone()
        if setting == "half_occupancy":
            z[0].occ = 0.5
        background[0]["A"].add_residue(z)
        if setting == "coordination":
            # Use deposited zinc-to-donor distances as explicit restraints solely for sensitivity.
            restraints = []
            for number, name in DONORS:
                distance = np.linalg.norm(xyz(z, "ZN") - xyz(residue(deposited, number), name))
                restraints.append(f"exte dist first chain A resi {number} atom {name} second chain A resi 301 atom ZN value {distance:.4f} sigma 0.12")
            extra.extend(["--keywords", *restraints])
    return refine(*spec, f"{setting}-{start}", background, extra, run_root=run_root)


def main():
    for entry in FREE:
        audit(entry, ROOT / "baseline" / entry / "fit.mtz")
    with ThreadPoolExecutor(max_workers=4) as pool:
        for folder in pool.map(omit_run, RUNS):
            print(folder.relative_to(ROOT), flush=True)
        jobs = []
        for spec in RUNS:
            settings = ["main", "tight", "loose", "deposited_background"]
            if spec[0] == "11ce":
                settings += ["coordination", "half_occupancy"]
            for setting in settings:
                for start in STARTS:
                    jobs.append(pool.submit(alternative, spec, start, setting))
        for job in jobs:
            print(job.result().relative_to(ROOT), flush=True)


if __name__ == "__main__":
    main()
