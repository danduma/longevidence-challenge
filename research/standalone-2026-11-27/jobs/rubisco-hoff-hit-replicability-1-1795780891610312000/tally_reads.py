"""Rebuild exact-anchor counts from complete public FASTQs cached in reads/."""
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parent


def tally(row):
    run = row["run_accession"]
    candidates = [ROOT / folder / f"{run}.fastq.gz" for folder in ("reads", "raw")]
    raw = next((path for path in candidates if path.is_file()
                and path.stat().st_size == int(row["fastq_bytes"])), None)
    plain = ROOT / "sra-fastq" / f"{run}.fastq"
    if raw is None and not plain.exists():
        return run, False
    destination = ROOT / "sources/counts" / f"{run}.tsv.gz"
    if raw is not None:
        with raw.open("rb") as stream:
            assert hashlib.file_digest(stream, "md5").hexdigest() == row["fastq_md5"], run
    else:
        raw = plain
    raw_counts = subprocess.check_output(
        [str(ROOT / "count_reads"), str(ROOT / "sources/barcodes.fa"), str(raw)]
    )
    assert int(raw_counts.split(b"\n", 1)[0].split()[1]) == int(row["read_count"]), run
    destination.write_bytes(gzip.compress(raw_counts, mtime=0))
    return run, True


if __name__ == "__main__":
    subprocess.run(["cc", "-O3", "-Wall", "-Wextra", str(ROOT / "count_reads.c"),
                    "-lz", "-o", str(ROOT / "count_reads")], check=True)
    (ROOT / "sources/counts").mkdir(exist_ok=True)
    with (ROOT / "sources/ena-readcount.tsv").open() as stream:
        rows = [row for row in csv.DictReader(stream, delimiter="\t")
                if row["sample_alias"].startswith("O22")]
    with ThreadPoolExecutor(max_workers=6) as pool:
        state = dict(pool.map(tally, rows))
    missing = sorted(run for run, counted in state.items() if not counted)
    if missing:
        raise SystemExit(f"Missing complete FASTQ for {', '.join(missing)}")
