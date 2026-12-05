"""Run the independent HOFF checks in a job-local Python 3.12 environment."""
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent


def main():
    environment = ROOT / ".verify-env"
    python = environment / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    temporary = ROOT / ".tmp"
    temporary.mkdir(exist_ok=True)
    env = dict(os.environ, UV_CACHE_DIR=str(ROOT / ".uv-cache"),
               UV_PYTHON_INSTALL_DIR=str(ROOT / ".uv-python"), TMPDIR=str(temporary),
               TMP=str(temporary), TEMP=str(temporary), PYTHONNOUSERSITE="1")
    env.pop("PYTHONPATH", None)
    if not (environment / ".ready").is_file() or not python.is_file():
        uv = shutil.which("uv")
        if uv is None:
            sys.exit("uv is required on PATH to provision the job-local Python 3.12 environment")
        subprocess.run([uv, "venv", "--allow-existing", "--python", "3.12", str(environment)],
                       cwd=ROOT, env=env, check=True)
        subprocess.run([uv, "pip", "sync", "--python", str(python), "requirements.txt"],
                       cwd=ROOT, env=env, check=True)
        (environment / ".ready").touch()
    for args in (["initial_overlap.py", "--verify"], ["verify_replay.py"]):
        subprocess.run([str(python), "-B", *args], cwd=ROOT, env=env, check=True)


if __name__ == "__main__":
    main()
