"""Re-integrate all cases and independently score residence by segment overlap."""
from pathlib import Path
import json
import tempfile
import numpy as np

from analysis import ROOT, CASES, SCHEDULES, replay, summarize

def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:
            compare(a[k],b[k])
    elif isinstance(a,list):
        assert len(a)==len(b)
        for x,y in zip(a,b):
            compare(x,y)
    elif isinstance(a,float):
        np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-9)
    else:
        assert a==b

with tempfile.TemporaryDirectory(dir=ROOT) as temp:
    fresh = replay(Path(temp), "direct")
recomputed = summarize(fresh)
compare(recomputed,json.loads((ROOT/"results.json").read_text()))
cached = np.loadtxt(ROOT/"paired-residence.csv.gz",delimiter=",",skiprows=1)
assert len(cached)==sum(len(fresh[mm,dt,"original"][1]) for mm,dt in CASES)
for mm,dt in CASES:
    row = recomputed[f"{mm}_{dt}"]
    cohort = cached[(cached[:,0]==mm)&(cached[:,1]==dt)]
    a,ijk,_ = fresh[mm,dt,SCHEDULES[0]]
    b,_,_ = fresh[mm,dt,SCHEDULES[1]]
    np.testing.assert_array_equal(cohort[:,2:5],ijk)
    np.testing.assert_allclose(cohort[:,5:],np.column_stack((a,b)),atol=1e-9,rtol=1e-9)
    delta = a-b
    # Independently evaluated positive/negative witnesses at the same locations.
    assert np.all(delta[:,:4].sum(axis=1) > .001)
    assert np.all(delta[:,50:54].sum(axis=1) < -.001)
    assert np.all(delta[:,40:60] < -1e-4)
    assert np.all(delta.sum(axis=1) < -.5)
    assert np.all(np.cumsum(delta[:,::-1],axis=1) < -.01)
    # Check mixed signs in the independent microscopy range, including its volume.
    sub = delta[:,30:80]
    mixed = np.any(sub>1e-6,axis=1)&np.any(sub< -1e-6,axis=1)
    assert .04 < mixed.mean() < .09
    assert mixed.sum()==row["windows"]["wang_devitrification"]["crossing"]
    for d in ("myocardium","specimen"):
        r,f = (row["rates_C_per_min"][s][d] for s in SCHEDULES)
        assert f["all"]>r["all"] and r["glass"]>f["glass"]
assert recomputed["0.5_0.005"]["max_step_refinement_change_s_per_bin"] < .0002
print("Verified paired exposure, opposite-sign witnesses, and rate and unweighted comparisons.")
