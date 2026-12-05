#!/bin/sh
# Run from any directory after preparing the pinned environment with bootstrap.sh.
set -eu
cd "$(dirname "$0")"
if [ ! -x .venv/bin/python ]; then
    printf '%s\n' 'Prepare the pinned environment with sh bootstrap.sh first.' >&2
    exit 1
fi
export PYTHONOPTIMIZE=0
.venv/bin/python -B preflight.py
if [ ! -d work_runs ]; then
    tar -xzf fit-evidence.tar.gz work_runs
fi
.venv/bin/python -B verify.py
.venv/bin/python -B isolation_check.py
