"""Replay C01 with a passive myocardial residence observer."""
import sys
sys.dont_write_bytecode = True

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import json
import subprocess
import numpy as np

ROOT = Path(__file__).resolve().parent
# C01's preparation function is reused verbatim via the archived module.
source = ROOT / "sources"
sys.path.insert(0, str(source))
import run as c01

CASES = [(0.9, 0.02), (0.75, 0.02), (0.5, 0.01), (0.5, 0.005)]
SCHEDULES = ("original", "flat")
EDGES = np.arange(-100., -39.99, .5)
EPS = 1e-6  # seconds per bin, roundoff screen only
WINDOWS = {"hazard": (-100, -40), "isothermal": (-80, -70),
           "scan_sensitivity": (-80, -60), "wang_devitrification": (-85, -60)}

def build(work):
    original = (source / "schedule.cpp").read_text()
    edits = {
        '#include <limits>': '#include <limits>\n#include <stdexcept>',
        'using namespace std;': 'using namespace std;\n#include "observer.hpp"',
        'if(argc!=2)return 2;': 'if(argc!=4)return 2;',
        'double lows[4]': 'bool direct=string(argv[3])=="direct"; Residence residence(n,direct);\n double lows[4]',
        'for(int i=0;i<n;i++)T[i]+=dt*r2[i];': '''
        for(int i=0;i<n;i++){
          double next=T[i]+dt*r2[i];
          if(lab[i]==2) residence.add(i,T[i],next,time,dt,direct);
          T[i]=next;
        }''',
        'rhs(T,duration,r);': 'residence.write(argv[2],lab,direct);\n rhs(T,duration,r);',
    }
    for old, new in edits.items():
        if original.count(old) != 1:
            raise ValueError(old)
        original = original.replace(old, new)
    cpp = work / "observed.cpp"
    cpp.write_text(original)
    exe = work / "solver"
    subprocess.run(["c++", "-O3", "-std=c++17", "-I", str(ROOT), str(cpp), "-o", str(exe)], check=True)
    return exe

def replay(work, mode):
    exe = build(work)
    meshes = {mm: c01.prepare(mm, 1.83) for mm in dict(CASES)}
    def solve(job):
        mm, dt, schedule = job
        _, labels, _, faces, body, ijk = meshes[mm]
        tag = f"{mm}_{dt}_{schedule}"
        inp = work / (tag + ".input")
        out = work / (tag + ".csv")
        controls = c01.FAMILY[schedule]
        inp.write_text(f'{len(labels)} {len(faces)} {mm*.001:.17g} {dt} 70 1 2 0 -150 '
                       + ' '.join(f'{u:.17g}' for u in controls) + '\n' + body)
        rates = json.loads(subprocess.check_output([exe, inp, out, mode], text=True))
        raw = np.loadtxt(out, delimiter=",")
        assert np.array_equal(raw[:, 0], np.flatnonzero(labels == 2))
        assert np.all(np.isfinite(raw)) and np.all(raw[:, 1:] > 0)
        return raw[:, 1:], ijk[labels == 2], rates
    jobs = [(mm,dt,s) for mm,dt in CASES for s in SCHEDULES]
    with ThreadPoolExecutor(max_workers=3) as pool:
        return dict(zip(jobs, pool.map(solve,jobs)))

def summarize(samples):
    runs = {}
    for mm,dt in CASES:
        ramp,ijk,rates_r = samples[mm,dt,"original"]
        flat,_,rates_f = samples[mm,dt,"flat"]
        rate = {s: {d: {w:r[d][w]["rate"] for w in ("all","glass","window")}
                    for d in ("myocardium","specimen")}
                for s,r in zip(SCHEDULES,(rates_r,rates_f))}
        assert all(abs(r["energy_rel_error"])<1e-5 and r["myocardium"]["missing_100_40"]==0
                   for r in (rates_r,rates_f))
        delta = ramp-flat
        result = dict(voxels=len(ijk),volume_mm3=len(ijk)*mm**3,rates_C_per_min=rate,
                      endpoint_C={s:[r["myocardium"]["cold"],r["myocardium"]["hot"]]
                                  for s,r in zip(SCHEDULES,(rates_r,rates_f))},
                      windows={})
        for name,(lo,hi) in WINDOWS.items():
            idx = (EDGES[:-1]>=lo)&(EDGES[1:]<=hi)
            d = delta[:,idx]
            pos = np.any(d>EPS,axis=1)
            neg = np.any(d< -EPS,axis=1)
            total = d.sum(axis=1)
            result["windows"][name] = dict(
                support_C=[lo,hi], crossing=int(sum(pos&neg)),
                ramp_shorter_every_bin=int(sum(~pos&neg)),
                flat_shorter_every_bin=int(sum(pos&~neg)), tied=int(sum(~(pos|neg))),
                mean_ramp_seconds=float(ramp[:,idx].sum(axis=1).mean()),
                mean_flat_seconds=float(flat[:,idx].sum(axis=1).mean()),
                total_ramp_shorter=int(sum(total< -EPS)),
                total_flat_shorter=int(sum(total>EPS)),
                total_delta_range_seconds=[float(total.min()),float(total.max())],
                bin_mean_delta_range_seconds=[float(d.mean(axis=0).min()),float(d.mean(axis=0).max())])
        positive = (delta > EPS).sum(axis=0)
        negative = (delta < -EPS).sum(axis=0)
        result["largest_warm_tail_delta_s"] = float(np.cumsum(delta[:,::-1],axis=1).max())
        result["bin_sign_counts"] = dict(ramp_longer=positive.tolist(), ramp_shorter=negative.tolist())
        # Bracket the first negative bin by the last earlier positive bin.
        first_negative = np.argmax(delta < -EPS, axis=1)
        earlier = np.arange(delta.shape[1]) < first_negative[:,None]
        last_positive = np.max(np.where(earlier & (delta > EPS), np.arange(delta.shape[1]), -1), axis=1)
        assert np.all(last_positive >= 0)
        result["all_first_crossing_brackets_C"] = [
            float(EDGES[last_positive.min()]), float(EDGES[first_negative.max()+1])]
        result["witness_bands_s"] = {
            str(lo): [float(d.min()), float(d.max())]
            for lo,hi in [(-100,-98), (-75,-73)]
            for d in [delta[:, (EDGES[:-1]>=lo)&(EDGES[1:]<=hi)].sum(axis=1)]
        }
        if mm == .5 and dt == .005:
            prior_ramp,_,_ = samples[mm,.01,"original"]
            prior_flat,_,_ = samples[mm,.01,"flat"]
            result["max_step_refinement_change_s_per_bin"] = float(
                np.max(np.abs(delta-(prior_ramp-prior_flat))))
        runs[f"{mm}_{dt}"] = result
    return runs

if __name__ == "__main__":
    import tempfile
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        samples = replay(Path(temp), "crossing")
        runs = summarize(samples)
        (ROOT/"results.json").write_text(json.dumps(runs,indent=2)+"\n")
        with gzip.open(ROOT/"paired-residence.csv.gz","wt") as out:
            columns = [f"{s}_{lo:g}_to_{hi:g}_s" for s in SCHEDULES for lo,hi in zip(EDGES,EDGES[1:])]
            out.write(",".join(["mm","dt_s","i","j","k",*columns])+"\n")
            for mm,dt in CASES:
                ramp,ijk,_ = samples[mm,dt,"original"]
                flat,_,_ = samples[mm,dt,"flat"]
                np.savetxt(out,np.column_stack((np.full(len(ijk),mm),np.full(len(ijk),dt),ijk,ramp,flat)),
                           delimiter=",",fmt=["%.2f","%.3f","%d","%d","%d"]+["%.12g"]*240)
