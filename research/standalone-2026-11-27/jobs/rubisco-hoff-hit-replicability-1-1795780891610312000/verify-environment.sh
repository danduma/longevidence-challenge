#!/bin/sh
set -eu
cd "$(dirname "$0")"
.venv/bin/python -B verify.py
.venv/bin/python -B verify_reads.py
