"""Refit the endpoint curve after every nonempty catalytic position subset."""
import ast
import csv
from itertools import combinations
import json
import math
from statistics import mean, median

import baseline as b

SITES = (166, 191, 193, 194, 287, 329)
COLUMNS = [f"NP_11_66_{i}" for group in b.GROUPS for i in group]


def provenance():
    code = ast.parse((b.ROOT / "sources/calculate_enrichment.py").read_text())
    lookup = next(ast.literal_eval(node.value) for node in ast.walk(code)
                  if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
                  and node.targets[0].id == "T0_LOOKUP")
    with (b.ROOT / "sources/ena.tsv").open() as handle:
        runs = {row["library_name"]: row["run_accession"]
                for row in csv.DictReader(handle, delimiter="\t")}
    return {col: [runs[col], runs[next(pre for pre, posts in lookup.items() if col in posts)]]
            for col in COLUMNS}


def calculate():
    join = provenance()
    with b.DATA.open() as handle:
        controls = [row for row in csv.DictReader(handle) if int(row["position"]) in SITES]
    cohort = [(name, status, data) for name, status, data in b.load()
              if status == "interior" and data[0] not in SITES]
    scenarios = {}
    for size in range(1, len(SITES) + 1):
        for sites in combinations(SITES, size):
            anchors = [median(float(r[col]) for r in controls
                              if int(r["position"]) in sites and r[col]) for col in COLUMNS]
            shifts = dict(zip(COLUMNS, anchors))
            coefficients = [[(1/(1-shifts[f"NP_11_66_{i}"]), shifts[f"NP_11_66_{i}"])
                             for i in group] for group in b.GROUPS]
            scores = {}
            for name, _, (_, groups, _, _, _) in cohort:
                avgs = [sum(s*(y-a) for y, (s,a) in zip(values, coef))/len(values)
                        for values, coef in zip(groups, coefficients)]
                status, k, v = b.endpoint_fit(avgs[0], avgs[-1])
                if status == "interior":
                    scores[name] = [v*(b.WT+b.C[i])/(k+b.C[i])-avgs[i] for i in (1,2)]
            scenarios[",".join(map(str, sites))] = scores
    common = set.intersection(*(set(scores) for scores in scenarios.values()))
    base = [entry for entry in cohort if entry[0] in common]
    output = {"accessions": join, "original_n": len(cohort), "common_n": len(base),
              "scenarios": {}, "published": {}}
    for key, scores in scenarios.items():
        output["scenarios"][key] = {"eligible_n": len(scores),
                                     "bias": [mean(scores[name][j] for name, _, _ in base)
                                              for j in (0,1)]}
    for i in (1,2):
        predicted = [d[4]*(b.WT+b.C[i])/(d[3]+b.C[i]) for _, _, d in base]
        observed = [d[2][i] for _, _, d in base]
        fits = [b.calibrated(base, i, fold) for fold in range(5)]
        errors = []
        for _, _, (pos, _, scores, _, _) in base:
            a, l, h = fits[pos % 5]
            errors.append(a+l*scores[0]+h*scores[-1]-scores[i])
        mp, my = mean(predicted), mean(observed)
        slope = sum((p-mp)*(y-my) for p,y in zip(predicted,observed))/sum((p-mp)**2 for p in predicted)
        output["published"][str(b.DOSES[i])] = {
            "bias": mp-my,
            "curve_rmse": math.sqrt(mean((p-y)**2 for p,y in zip(predicted,observed))),
            "oracle_affine_rmse": math.sqrt(mean((my+slope*(p-mp)-y)**2 for p,y in zip(predicted,observed))),
            "position_cv_rmse": math.sqrt(mean(e*e for e in errors))}
    return output


if __name__ == "__main__":
    (b.ROOT / "results.json").write_text(json.dumps(calculate(), indent=2) + "\n")
