"""Run one native-refinement baseline per crystal with the deposited flags."""
import subprocess
import sys

from reflections import FREE, ROOT, audit

for entry, flag in FREE.items():
    directory = ROOT / "baseline" / entry
    directory.mkdir(parents=True, exist_ok=True)
    with (directory / "run.log").open("w") as log:
        subprocess.run(
            [sys.executable, "-m", "servalcat", "refine_xtal_norefmac",
             "--hklin", f"../../sources/{entry}-sf.cif.gz",
             "--model", f"../../sources/{entry}.cif", "--monlib", "../../monlib",
             "--free", str(flag), "--labin", "FP,SIGFP,FreeR_flag", "--ncycle", "5",
             "--source", "xray", "--use_in_est", "work", "--hydrogen", "no", "-o", "fit"],
            cwd=directory, stdout=log, stderr=subprocess.STDOUT, check=True)
    print(entry, audit(entry, directory / "fit.mtz"), flush=True)
