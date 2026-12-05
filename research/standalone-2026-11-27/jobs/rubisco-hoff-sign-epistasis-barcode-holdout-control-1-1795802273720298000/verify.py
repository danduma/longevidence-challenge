"""Independently reconstruct channel scores and verify every split tally."""
import csv
import itertools as it
import json
import math
from collections import defaultdict
from functools import cache
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
D, H = (1, 3, 5, 7), (2, 4, 6)
TIMES = (0, 3.7, 8.6, 10.1)


def read(filename, delimiter=","):
    with (SOURCE / filename).open(newline="") as f:
        return list(csv.DictReader(f, delimiter=delimiter))


def load():
    headers = (SOURCE / "barcodes.fa").read_text().splitlines()[::2]
    ids = {line[1:] for line in headers}
    sequences = (SOURCE / "barcodes.fa").read_text().splitlines()[1::2]
    assert len(sequences) == len(set(sequences))
    assert len(headers) == len(ids)
    raw = {r["sgRNA"]: r for r in read("pacbio-counts.tsv", "\t") if r["sgRNA"] in ids}
    assert len(raw) == len(ids)
    columns = {(int(x["replicate"]), float(x["time"])): "sample" + x["sample"][5:]
               for x in read("samplesheet.csv") if x["condition"] == "CL_N2"}
    by_genotype = defaultdict(dict)
    for c in D + H:
        counts = {k: tuple(int(row[columns[c, t]]) for t in TIMES) for k, row in raw.items()}
        ratios = [[], [], [], []]
        for seq in counts.values():
            if all(seq):
                gm = math.prod(seq) ** .25
                for bucket, value in zip(ratios, seq):
                    bucket.append(math.log(value / gm))
        factors = tuple(math.exp(median(a)) for a in ratios)
        for label, (a, b, d, e) in counts.items():
            if not a:
                continue
            values = [(v / f + .5) for v, f in zip((a, b, d, e), factors)]
            _, y, z, w = [math.log2(value / values[0]) for value in values]
            score = (8.6*y + 6.4*z + 1.5*w) / 10.1
            weight = math.sqrt((a + .5)*(min(b, d, e) + .5)/(a + min(b, d, e) + 1))
            g, tag = label.rsplit("|", 1)
            by_genotype[g].setdefault(tag, {})[c] = a, score, weight
    return by_genotype


def aggregate(lineages, tags, channels, depth):
    answer = []
    for c in channels:
        terms = [lineages[t].get(c, (0, 0., 0.)) for t in tags]
        terms = [(s, w) for n, s, w in terms if n >= depth]
        if not terms:
            return ()
        answer.append(math.fsum(s*w for s, w in terms) / math.fsum(w for _, w in terms))
    return tuple(answer)


def verify():
    data = load()
    submitted = json.loads((ROOT / "results.json").read_text())
    assert submitted["discovery"] == list(D) and submitted["held"] == list(H)
    assert set(submitted["rows"]) == {f"{m}_start{d}" for m in ("partition", "singleton_pair", "singleton_shared")
                                      for d in (1, 10)}
    full = {g: aggregate(v, v, D + H, 1) for g, v in data.items()}
    catalog = dict(line.split() for line in (SOURCE / "genotypes.tsv").read_text().splitlines())
    pooled = {x["sgRNA_target"]: float(x["mean_fitness"])
              for x in read("hoff-pooled-fitness.csv")
              if x["condition"] == "CL_N2" and x["mean_fitness"]}
    calls = {}
    for db in sorted(catalog):
        pair = db.split(",")
        if len(pair) != 2 or catalog[db] != "combinatorial":
            continue
        if any(catalog.get(g) != "combiANDsatur" for g in pair):
            continue
        if not all(full.get(g) for g in ["WT", db, *pair]):
            continue
        for f, b in (pair, pair[::-1]):
            x = [p-q for p,q in zip(full[f], full["WT"])]
            y = [p-q for p,q in zip(full[db], full[b])]
            if sum(x[:4])*sum(y[:4]) < 0:
                sign = 1 if sum(x[:4]) > 0 else -1
                agree = all(sign*p > 0 > sign*q for p,q in zip(x[4:],y[4:]))
                calls[db, f, b] = sign, agree

    assert len(calls) == 97 and sum(a for _, a in calls.values()) == 15
    for key, rows in submitted["rows"].items():
        mode, depth = key.split("_start")
        depth = int(depth)

        @cache
        def options(g):
            lineages = data[g]
            tags = frozenset(t for t, obs in lineages.items()
                             if max(v[0] for v in obs.values()) >= depth)

            @cache
            def score(channels, subset):
                return aggregate(lineages, sorted(subset), channels, depth)

            if mode == "singleton_pair":
                selections = ((frozenset([a]), frozenset([b]))
                              for a in tags for b in tags if a != b)
            elif mode == "singleton_shared":
                selections = ((frozenset([tag]), frozenset([tag])) for tag in tags)
            else:
                sizes = range(1, len(tags)) if g != "WT" else {1, len(tags)-1}
                subsets = (frozenset(s) for k in sizes if 0 < k < len(tags)
                           for s in it.combinations(tags, k))
                selections = ((subset, tags - subset) for subset in subsets)
            result = []
            for a, b in selections:
                d, h = score(D, a), score(H, b)
                if d and h:
                    result.append((sum(d), *h))
            return result

        @cache
        def compare(a, b):
            u, v = options(a), options(b)
            directions = [tuple(x > y for x, y in zip(i, j)) for i in u for j in v]
            return len(u)*len(v), sum(d[0] for d in directions), sum(all(d) for d in directions)

        assert len(rows) == len(calls)
        assert {(r["double"], r["focal"], r["background"]) for r in rows} == calls.keys()
        for row in rows:
            db, f, b = (row[k] for k in ("double", "focal", "background"))
            sign, agree = calls[db, f, b]
            assert row["shared_barcode_held_agreement"] == agree
            same_pooled = (all(g in pooled for g in (db, f, b, "WT"))
                           and sign*(pooled[f] - pooled["WT"]) > 0
                           and sign*(pooled[db] - pooled[b]) < 0)
            assert row["pooled_reversal_same_orientation"] == same_pooled
            assert row["genotype_options"] == {g: len(options(g)) for g in (db, f, b, "WT")}
            x, y = (compare(f, "WT"), compare(b, db)) if sign > 0 else (
                compare("WT", f), compare(db, b))
            observed = tuple(row[k] for k in (
                "covered", "discovery_preserved", "both_directions_all_held"))
            assert observed == tuple(a*b for a,b in zip(x,y)), (key, db, f, observed)
        print(key, "verified", len(rows), "candidate tallies")


if __name__ == "__main__":
    verify()
