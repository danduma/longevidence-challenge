"""Fetch and validate the public continuous-light O2 FASTQs."""
import csv
import hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import time

ROOT = Path(__file__).resolve().parent


def fetch(row):
    name = row["run_accession"] + ".fastq.gz"
    dest = ROOT / "reads" / name
    partial = dest.with_suffix(".part")
    url = "https://" + row["fastq_ftp"]
    size = int(row["fastq_bytes"])
    if not dest.exists():
        prior = [p / name for p in (ROOT / "raw", ROOT / "sources") if (p / name).is_file()]
        if prior:
            best = max(prior, key=lambda p: p.stat().st_size)
            if not partial.exists() or best.stat().st_size > partial.stat().st_size:
                shutil.copyfile(best, partial)
        for attempt in range(6):
            if partial.exists() and partial.stat().st_size == size:
                break
            subprocess.run(["curl", "-fLsS", "--max-time", "180", "-C", "-", "-o",
                            str(partial), url], check=False)
            time.sleep(min(30, 2 ** attempt))
        assert partial.stat().st_size == size, partial
        with partial.open("rb") as stream:
            assert hashlib.file_digest(stream, "md5").hexdigest() == row["fastq_md5"], partial
        partial.replace(dest)
    assert dest.stat().st_size == size, dest
    with dest.open("rb") as stream:
        assert hashlib.file_digest(stream, "md5").hexdigest() == row["fastq_md5"], dest
    print(row["sample_alias"], dest.name, flush=True)


if __name__ == "__main__":
    (ROOT / "reads").mkdir(exist_ok=True)
    with (ROOT / "sources/ena.tsv").open() as stream:
        rows = [r for r in csv.DictReader(stream, delimiter="\t")
                if r["sample_alias"].startswith("O22")]
    priority = {"O22B8", "O22C7", "O22C1", "O22C2", "O22C4", "O22D2", "O22D4", "O22D3"}
    rows.sort(key=lambda r: (r["sample_alias"] not in priority,
                             int(r["run_accession"][3:])))
    with ThreadPoolExecutor(max_workers=8) as pool:
        list(pool.map(fetch, rows))
