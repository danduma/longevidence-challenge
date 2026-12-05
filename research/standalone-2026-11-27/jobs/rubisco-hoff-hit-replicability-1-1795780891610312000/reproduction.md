# Reproduction

The cached inputs are the original selected-barcode FASTA, the original
N₂ count table, ENA run metadata, the Version 3 merged benchmark CSV, the
v0.4 pooled fitness export and the accession-keyed O₂ count files under
`sources/counts/`. Attribution is in `sources/ATTRIBUTION.md`.

Create the environment from the job directory with CPython 3.11 or
newer. Verification was run with CPython 3.14. The environment can be
recreated after moving the job or switching platforms.

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip --disable-pip-version-check --no-cache-dir install -r requirements.txt
```

On macOS 14 or newer with ARM64 and CPython 3.14, the bundled wheel
allows offline setup. Add `--no-index --find-links wheels` to the install
command. On other platforms use pip with the pinned requirement above and a
compatible Python interpreter in place of `python3.14` when creating the environment.

To run the exact submitted verification command, use

```sh
sh verify-environment.sh
```

The wrapper invokes `.venv/bin/python -B verify.py` and then
`.venv/bin/python -B verify_reads.py`. To regenerate the decision table and
results, run `.venv/bin/python -B analysis.py --calls hit-calls.csv > results.json`.

The independent verifier loads the count inputs, fits an array-based
estimator, checks the candidate decision table and asserts overlap,
conditioned expectations and sensitivities. It requires all eight
channels in each condition. Anaerobic channel 8 has two available time points.

To reacquire the FASTQs and rebuild the compact count cache, use
`.venv/bin/python -B fetch_reads.py` followed by `.venv/bin/python -B tally_reads.py`.
The first command validates each ENA file's byte count and MD5. The second
needs a C compiler and zlib. If public ENA file transfers stall, obtain
the matching NCBI SRA normalized file, run `vdb-validate`, and export the
single-end reads with `fasterq-dump`. Place complete FASTQ exports under
`sra-fastq/ACCESSION.fastq`. The tally step checks every run's read count
against the ENA metadata. It prefers a complete ENA FASTQ when available.
`verify_reads.py` uses a separate Python matcher for the bundled checksum-validated ENA
file at `reads/ERR14334215.fastq.gz`. This independently verifies one full run.
The decisive result verifier reconstructs the analysis from all compact count files and checks their hashes and ENA totals. Gzip encoding can differ across platforms, so keep the distributed count files when checking the distributed manifest.

The authors' v0.4 pooled CSV was flattened from the archived
`result_lfcSE_Pearson_Weighted_sameWeight.Rdata` using
`extract_pooled.py` with the Python rdata package.
