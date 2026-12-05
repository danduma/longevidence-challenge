#!/bin/sh
# Requires MAFFT 7.526 and IQ-TREE 3.1.4 on PATH, or their executable paths below.
set -eu
cd "$(dirname "$0")"
mkdir -p tree
.venv/bin/python -B prepare.py
"${MAFFT:-mafft}" --quiet --thread 1 --globalpair --maxiterate 1000 tree/reference.fa > tree/reference.aln
"${MAFFT:-mafft}" --quiet --thread 1 --addfragments tree/fragments.fa --keeplength tree/reference.aln > tree/combined.aln
"${IQTREE:-iqtree3}" -s tree/reference.aln -m LG -seed 1701 -T 1 --prefix tree/lg -redo
