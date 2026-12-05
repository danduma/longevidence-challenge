"""Independently recount one complete O2 run and check all cached assignments."""
import collections
import csv
import gzip
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def verify(run):
    meta = next(r for r in csv.DictReader((ROOT / "sources/ena.tsv").open(),
                                         delimiter="\t") if r["run_accession"] == run)
    file_name = f"{run}.fastq.gz"
    raw = next(ROOT / folder / file_name for folder in ("reads", "raw")
               if (ROOT / folder / file_name).is_file()
               and (ROOT / folder / file_name).stat().st_size == int(meta["fastq_bytes"]))
    with raw.open("rb") as stream:
        assert hashlib.file_digest(stream, "md5").hexdigest() == meta["fastq_md5"]
    fasta = (ROOT / "sources/barcodes.fa").read_bytes().splitlines()
    lookup = dict(zip(fasta[1::2], (key[1:] for key in fasta[::2])))
    lengths = sorted(set(map(len, lookup)))
    found = collections.Counter()
    reads = 0
    with gzip.open(raw, "rb") as stream:
        for header in stream:
            seq, separator, quality = (next(stream).rstrip() for _ in range(3))
            assert header.startswith(b"@") and separator.startswith(b"+") and len(quality) == len(seq)
            reads += 1
            upto = 0
            matches = set()
            while (loc := seq.find(b"TCTAGATGCT", upto)) >= 0:
                upto = loc + 1
                for length in lengths:
                    if loc >= length and (name := lookup.get(seq[loc - length:loc])) is not None:
                        matches.add(name)
            if len(matches) == 1:
                found[matches.pop()] += 1
    with gzip.open(ROOT / "sources/counts" / f"{run}.tsv.gz") as stream:
        marker, total, matched = stream.readline().split()
        assert marker == b"#reads"
        expected = {name: int(count) for name, count in map(bytes.split, stream)}
    assert found == expected and reads == int(total) and found.total() == int(matched)
    print(f"Verified {found.total():,} assignments across {reads:,} reads for {run}.")


if __name__ == "__main__":
    verify(sys.argv[1] if len(sys.argv) > 1 else "ERR14334215")
