# Rubisco CO₂ replay archive staging

The archive unit is one public PRJNA1181558 run. The inputs are the 5% CO₂ selection (SRR31209163), its t0 comparator (SRR31209161), the WT-only control (SRR31209172) and the PacBio barcode-association library (SRR31209173). The read-level unit is one decoded biological FASTQ record from a run that ENA labels SINGLE.

The earlier pilot compared SRA quick-stat totals with ENA and recovered original names from remote prefixes. Those checks already established archive metadata consistency and prefix access. Complete local payload validation and full-stream decoding establish whether those run inputs are ready for the same replay investigation. The timed-out staging attempt left four complete objects and the corresponding HTTP receipts. This job reused those files, reran the full verifier and acquired fresh conditional samples spanning the first multipart boundary and the final 4,096 bytes of each object. This is a supporting receipt for the replay branch of the existing held-dose normalization investigation (ledger investigation rubisco-held-dose-prediction). It adds zero investigations.

## Results

All four local objects reproduced their S3 multipart ETags and passed VDB validation. Every run's fully decoded read and base totals equaled ENA's file report.

| Run | SRA bytes | Decoded reads | Decoded bases | ENA prefix records matched | Prior SRA prefix records matched |
| --- | ---: | ---: | ---: | ---: | ---: |
| SRR31209161 | 285,423,617 | 10,713,878 | 717,829,826 | 121,531 | 1,000 |
| SRR31209163 | 321,308,259 | 11,887,453 | 796,459,351 | 127,633 | 1,000 |
| SRR31209172 | 219,682,321 | 8,060,139 | 540,029,313 | 131,042 | 1,000 |
| SRR31209173 | 5,693,303,389 | 1,930,365 | 11,909,299,803 | 3,527 | 250 |
| **Total** | **6,519,717,586** | **32,591,835** | **13,963,618,293** | **383,733** | **3,250** |

The PacBio archive contains 1,884,206 names ending in `/ccs`, 23,071 ending in `/ccs/fwd` and 23,088 ending in `/ccs/rev`. The 46,159 strand-suffixed names account for 2.39% of the complete run. The first 3,527 ENA records all have the unsuffixed CCS form. An exact `/ccs`-suffix filter would therefore drop records that follow PacBio's by-strand CCS naming convention. The census classifies names. It supplies no BAM read-group tags or evidence about how the historical barcode workflow weighted paired strand records. [PacBio BAM v13.1 specification](https://pacbiofileformats.readthedocs.io/en/13.1/BAM.html)

Use the complete archive for the existing single-pair replay. A downstream sensitivity check can measure how barcode support and archived anchor agreement change when strand-suffixed records are excluded, with the complete decode as the baseline.

## Acquisition and checks

- The acquisition uses S3's native multipart ranges, requested by part number with an `If-Match` condition. It accepts HTTP 206 only with the expected inclusive offsets, total length, ETag and S3 version ID. Complete parts are reusable after interruptions.
- The t0 archive uses nine retained conditional HTTP range receipts and bodies from the prior pilot. Their byte spans are aligned to the 8 MiB multipart boundaries. The prior pilot reported a multipart ETag mismatch during staging. The finalized cached range bodies available to this attempt reproduce the published multipart ETag.
- The verifier reads the assembled objects in order, checks coverage and re-derives the multipart ETag and SHA-256 independently of the downloader. The earlier wrong-ETag request returned HTTP 412. An earlier one-byte corruption control was rejected. The new eight conditional samples each returned HTTP 206 with the pinned ETag and version ID and matched the local bytes.
- NCBI SRA Toolkit 3.4.1 validates each local object and streams biological reads as four-line FASTQ records with original names. The parser checks record framing and lengths, derives read and base totals, and compares those totals against the dated ENA file report.
- The comparison uses every complete FASTQ record recoverable from the cached ENA gzip prefixes. It checks run and spot ordinal, original identifier, sequence and quality. ENA prefixes each record with an archive accession and appends a read ordinal to the original name. The check strips only those known additions. All existing SRA prefix records are also compared with the local decode.
- The PacBio name check tests for the original `/ccs` suffix. The filename of ENA's export contains `subreads`. The older Biostars discussion concerns a different RS II run and supplies historical context about different views of PacBio reads. It provides no classification of the project studied here.

## Reproduction

From this directory, use Python 3 and curl. On macOS arm64, `sh setup-toolkit.sh` checks and extracts the cached public NCBI toolkit into `toolkit/`. On other platforms, set `SRA_BIN` to a local SRA Toolkit 3.4.1 binary directory. `python3 analysis.py` stages the pinned objects. The optional `SRA_WORKERS` environment variable sets the number of concurrent GETs. Omit staging when the checked local objects and their headers are already present. Allow roughly 13 GB of working storage when fetching all parts and keeping their assembled copies. The four assembled files are retained in `staging/` in this job. The HTTP receipts are also bundled in `range-receipts.tar.gz`, which can be extracted from the job root when using these exact cached objects. `python3 verify.py` checks the local objects from scratch and compares the independently recomputed output with `results.json`. `python3 range_probe.py` checks the eight cached probes and accepts `--fetch` to acquire them again. The result field `range_responses` describes the acquisition history of the cached assembly. A fresh staging run can use a different number of successful exchanges. `python3 verify.py --write` records the results of that new acquisition after all archive and prefix checks.

The ENA inputs and SRA prefixes are public archive data attributed to PRJNA1181558 and the source depositors. The NCBI source and toolkit retain their public domain notices. Documentation and discussion HTML snapshots retain their source attribution. The complete ENA FASTQ exports, original instrument files and historical sample sheets are outside the tested comparison. Name-order SHA-256 digests are provided for later full-export checks. VDB blob checksums are optional features of the deposits. The Toolkit logs any missing embedded checksums, and the separate multipart checksum covers all object bytes.

## Source evidence

- NCBI documents the public SRA run bucket and the accession-based Toolkit route. The archive's download and validation methods are established. [NCBI AWS download documentation](https://trace.ncbi.nlm.nih.gov/sra/docs/sra-aws-download/) [NCBI Toolkit prefetch and fasterq-dump guide](https://github.com/ncbi/sra-tools/wiki/08.-prefetch-and-fasterq-dump)
- AWS documents bounded retrieval by multipart part number, conditional GET and the composite checksum of an SSE-S3 multipart object. [GetObject API](https://docs.aws.amazon.com/AmazonS3/latest/API/API_GetObject.html) [S3 integrity checks](https://docs.aws.amazon.com/AmazonS3/latest/userguide/checking-object-integrity-upload.html)
- The Toolkit's tagged source describes `--origfmt`, `--split-spot` and biological-read filtering. The study deposits the relevant sequences under PRJNA1181558 and the workflow consumes one short-read FASTQ per sample. [Toolkit 3.4.1 source](https://raw.githubusercontent.com/ncbi/sra-tools/3.4.1/tools/external/sra-dump/fastq.c) [Released manuscript](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11839469/fullTextXML) [Pinned workflow](https://raw.githubusercontent.com/SavageLab/rubiscodms/b033bdc8ec6c170fa301a20be11152e416c6391f/nextseq_read_processing.smk)
- ENA reports the run layout, per-run reads and bases, and export filenames. Biostars supplies historical archive-format context for a separate PacBio run. [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJNA1181558) [Biostars discussion](https://test.biostars.org/p/58646/)
