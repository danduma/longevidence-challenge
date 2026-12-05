# Provenance and setup

The copied numerical and code inputs are from Opuu and Calvanese, Zenodo version 16531362 (record version index 10, fixed archive SHA-256 a54428ef94f075ec7d910cdaae9dbf6b3b1d11dbc2fe3f6869ac12b8b95ce3f0, publisher MD5 59461ce3f977075a3dd7245222ff6163). The recovered archive was checked against its deposited MD5. Members under `code_data/` were copied without modification.

| Local member | Archive member |
| --- | --- |
| design_db.csv | data/design_db.csv |
| all_tested.dat | code/reproduce_fig/data/all_tested.dat |
| all_tested.fasta | code/reproduce_fig/data/all_tested.fasta |
| all_tested_sb_dca.dat | code/reproduce_fig/data/all_tested_sb_dca.dat |
| make_fig.org | code/reproduce_fig/make_fig.org |
| seq_io.py | code/reproduce_fig/scripts/seq_io.py |
| scores.py | code/reproduce_fig/scripts/scores.py |

Data and code attribution remains with the Zenodo depositors, CC BY 4.0. The publication XML and supplemental text extraction are attributed to Lambert et al. and retained under the source CC BY 4.0 license. The 2022 neutral-network article is CC BY 4.0. The later experimental-feedback publication is CC BY-NC 4.0 and its XML is retained here as a research source snapshot. The Dagstuhl report retains its own attribution and license notice. Author code was inspected as text. The archive ranking runs use only the local analysis code and archived numerical inputs.

The ledger was searched for Lambert and Azoarcus and surfaced this investigation's queue entry, with the previously approved pilot and rejected distance-buffer extension checked in the read-only context. Literature searches covered the same assay, ranking with nearest neighbors and later experimental feedback. Searches targeted BioStars, SeqAnswers and Eterna/RNA discussion sites, with no matching ranking precedent surfaced. The Dagstuhl RNA-design seminar's section 5.15 is a primary specialist discussion of the parent work and gives no fixed-test matched ranking comparison. These checks establish search scope and do not establish exhaustive novelty. The DOI landing redirect and direct Zenodo web view were blocked during this check. Recovered versioned Zenodo metadata and open-access paper XML were available locally.

Run from this directory using CPython 3.14. The verifier runs offline after installation and reuses the cached archive files.

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip --no-cache-dir install -r requirements.txt
sh verify-environment.sh
```

On this Mac the default pip system certificate path failed with OSStatus -26276. The successful install used pip's `--use-deprecated=legacy-certs` option to use its bundled trust roots. Use the normal command where system certificate access works. Regenerate outputs with `.venv/bin/python -B analysis.py` with the thread variables from the wrapper. `rankings.npz` is keyed by fold and scenario. Row order is lexicographic within each held-out genotype set, which can be reconstructed from the archive and checked against the fold SHA-256. Neighbor support columns are nearest distance, number tied at nearest, distance to twentieth neighbor, number included, and number at distance ≤5.

The second attempt reuses the first attempt’s hash-pinned inputs and frozen analysis. The archived previous-review.json records the accepted scientific review and its exploratory DCA-only objection. The ledger contains the approved pilot as task context and has no registered investigation for this question. The coordinator rejected the earlier review’s validation classification because it requires a registered investigation. This package submits the first full receipt for registration under the existing task question. The [matched DCA-only control](matched-dca-report.md) adds no separate investigation.
