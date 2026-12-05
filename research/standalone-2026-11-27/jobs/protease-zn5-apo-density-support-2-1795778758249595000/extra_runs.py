"""Run matched non-site omissions and a weaker geometry sensitivity endpoint."""
from concurrent.futures import ThreadPoolExecutor
from analysis import RUNS, STARTS, alternative, model, refine, residue, BACKBONE
from summarize import matched_controls


def controls(spec):
    structure = model(spec[0])
    for row in matched_controls():
        for number, _ in row["atoms"]:
            r = residue(structure, number)
            for j in reversed(range(len(r))):
                if r[j].name not in BACKBONE:
                    del r[j]
    return refine(*spec, "control_omit", structure)


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(controls, spec) for spec in RUNS]
        jobs += [pool.submit(alternative, spec, start, "weak_geometry")
                 for spec in RUNS for start in STARTS]
        for job in jobs:
            print(job.result().name, flush=True)
