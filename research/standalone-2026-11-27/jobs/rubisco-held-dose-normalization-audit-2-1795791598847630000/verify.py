"""Independently replay the grid using the reciprocal endpoint interpolant."""
import csv
import json
from math import isclose, sqrt
from statistics import correlation, mean, median, pstdev

groups = ((1,2,3), (7,8,9), (4,5,6), (10,11,12), (13,14,15,16,17,18,37,38,39))
sites = (166,191,193,194,287,329)
columns = [f"NP_11_66_{i}" for group in groups for i in group]
with open("sources/2023_09_08_Ru_enrich_fits.csv") as handle:
    rows = list(csv.DictReader(handle))
expected = json.load(open("results.json"))
with open("sources/ena.tsv") as handle:
    accessions = {r["library_name"]:r["run_accession"] for r in csv.DictReader(handle, delimiter="\t")}
assert expected["accessions"] == {
    col: [accessions[col], accessions[f"NP_11_64_{11+(j%3)}"]]
    for j,col in enumerate(columns)}
lookup = open("sources/calculate_enrichment.py").read().split("T0_LOOKUP = ",1)[1].split("}",1)[0]
for col in columns:
    for line_group in lookup.split("'NP_11_64_")[1:]:
        if repr(col) in line_group:
            assert accessions["NP_11_64_" + line_group[:2]] == expected["accessions"][col][1]
            break
    else:
        raise AssertionError(col)

x,z = .2*.249, 5*.249
wt = .149
data = {}
for row in rows:
    pos = int(row["position"])
    if pos in sites or row["residue"] not in set("ACDEFGHIKLMNPQRSTVWY") or row["residue"] == row["WTresidue"]:
        continue
    if all(row[col] for col in columns):
        data[row["mutant"]] = (pos, tuple(float(row[col]) for col in columns))


def replay(population, anchors):
    result = {}
    for name, (pos, raw) in population.items():
        v = [(y-a)/(1-a) for y,a in zip(raw,anchors)]
        low, high = mean(v[:3]), mean(v[12:])
        if min(low, high) <= 0:
            continue
        u, w = (wt+x)/low, (wt+z)/high
        if w <= u:
            continue
        reciprocal_slope = (w-u)/(z-x)
        capacity = 1/reciprocal_slope
        affinity = u*capacity-x
        if not (.001 <= capacity <= 19.999 and .001 <= affinity <= 19.999):
            continue
        predictions = []
        for dose in (.3,.4):
            c = dose*.249
            t = (c-x)/(z-x)
            predictions.append((wt+c)/((1-t)*u+t*w))
        result[name] = (pos,low,high,predictions, (mean(v[3:6]),mean(v[6:9])))
    return result


original = replay(data, [0]*len(columns))
assert len(original) == expected["original_n"]
population = {name:data[name] for name in original}
grid = {}
for mask in range(1,64):
    panel = [s for j,s in enumerate(sites) if mask & (1 << j)]
    refs = [r for r in rows if int(r["position"]) in panel]
    grid[",".join(map(str,panel))] = replay(population, [
        median(float(r[col]) for r in refs if r[col]) for col in columns])
common = sorted(set.intersection(*(set(g) for g in grid.values())))
assert len(common) == expected["common_n"] == 6154
assert grid.keys() == expected["scenarios"].keys()


def agree(actual, stored):
    assert isclose(actual, stored, rel_tol=1e-10, abs_tol=1e-12), (actual, stored)


def bias(replay_rows, j):
    return mean(replay_rows[name][3][j]-replay_rows[name][4][j] for name in common)


def slope(x, y):
    return correlation(x,y)*pstdev(y)/pstdev(x)


for panel, scores in grid.items():
    assert len(scores) == expected["scenarios"][panel]["eligible_n"]
    for j in (0,1):
        agree(bias(scores,j), expected["scenarios"][panel]["bias"][j])

for j, dose in enumerate(("0.3","0.4")):
    records = [original[name] for name in common]
    preds = [record[3][j] for record in records]
    targets = [record[4][j] for record in records]
    m = expected["published"][dose]
    agree(bias(original,j), m["bias"])
    agree(sqrt(mean((p-y)**2 for p,y in zip(preds,targets))), m["curve_rmse"])
    oracle = pstdev(targets)*sqrt(1-correlation(preds,targets)**2)
    agree(oracle,m["oracle_affine_rmse"])
    errors = []
    for fold in range(5):
        training = [r for r in records if r[0]%5 != fold]
        lows, highs, ys = ([r[i] for r in training] for i in (1,2,4))
        ys = [y[j] for y in ys]
        high_on_low = slope(lows,highs)
        low_only = slope(lows,ys)
        ml,mh,my = mean(lows),mean(highs),mean(ys)
        high_residual = [h-mh-high_on_low*(l-ml) for l,h in zip(lows,highs)]
        high_coef = slope(high_residual,ys)
        low_coef = low_only-high_coef*high_on_low
        errors.extend(my+low_coef*(l-ml)+high_coef*(h-mh)-y[j]
                      for pos,l,h,_,y in records if pos%5 == fold)
    cv = sqrt(mean(e*e for e in errors))
    agree(cv,m["position_cv_rmse"])
    assert cv < oracle
    assert min(abs(bias(g,j)) for g in grid.values()) > .86*abs(m["bias"])
print("Verified all 63 refits, common cohort, archive joins and both calibration comparisons.")
