#!/bin/sh
# Native Apple Silicon setup. All generated state lands in this directory.
set -eu
cd "$(dirname "$0")"
export UV_CACHE_DIR="$PWD/.uv-cache" UV_NO_CONFIG=1
uv venv --python "${ZN5_PYTHON:-python3.14}" .venv
uv pip install --python .venv/bin/python --only-binary :all: --no-deps -r requirements.txt
mkdir -p antlr monlib
tar -xjf sources/antlr.tar.bz2 -C antlr
cp -R antlr/site-packages/. .venv/lib/python3.14/site-packages/
tar -xzf sources/monomers.tar.gz -C monlib --strip-components=1
