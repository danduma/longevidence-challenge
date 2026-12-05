#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p runtime
export TMPDIR="$PWD/runtime"
exec uv run --no-project --no-python-downloads --cache-dir runtime/uv-cache \
    --python 3.14 --with numpy==2.4.1 -- python -B verify.py
