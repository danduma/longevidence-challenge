#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p toolkit
python3 - <<'PY'
import hashlib
from pathlib import Path
archive = Path('sources/sratoolkit.3.4.1-mac-arm64.tar.gz')
expected = 'b38ec90f9c99805533c90684310b0495288890559c5af194f1074b72f4e95255'
if hashlib.sha256(archive.read_bytes()).hexdigest() != expected:
    raise SystemExit('SRA Toolkit archive SHA-256 mismatch')
PY
tar -xzf sources/sratoolkit.3.4.1-mac-arm64.tar.gz -C toolkit
cat > toolkit/user-settings.mkfg <<'EOF'
/repository/remote/disabled = "true"
/repository/user/cache-disabled = "true"
EOF
