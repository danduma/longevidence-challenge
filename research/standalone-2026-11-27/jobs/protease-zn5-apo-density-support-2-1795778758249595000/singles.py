"""Fit single-residue distal flips from the same omit backgrounds."""
from concurrent.futures import ThreadPoolExecutor
from analysis import RUNS, SINGLE, alternative

if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = [pool.submit(alternative, spec, start, "main") for spec in RUNS for start in SINGLE]
        for job in jobs:
            print(job.result().name, flush=True)
