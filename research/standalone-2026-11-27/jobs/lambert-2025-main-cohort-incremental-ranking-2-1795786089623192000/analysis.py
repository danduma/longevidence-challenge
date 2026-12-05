from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
from statistics import median

import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import norm
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"
FOLDS = ("BPR", "BPR-3D", "DCA", "DCA-SB", "RDM", "SB", "SB-3D", "VAE", "profile")
RELATED = ({"BPR", "BPR-3D"}, {"DCA", "DCA-SB"}, {"SB", "SB-3D"})
MARGIN = 0.05
THRESHOLDS = (-2.76, -3.06, -2.46)
SCENARIOS = ("primary", "related", "no_depth", "threshold_low", "threshold_high",
             "discordant_zero", "discordant_one")


def read_fasta():
    fasta = {}
    for record in (SOURCES / "all_tested.fasta").read_text().split(">")[1:]:
        name, *lines = record.splitlines()
        assert name not in fasta
        fasta[name] = "".join(lines)
    return fasta


def read_table(filename):
    table = {}
    for line in (SOURCES / filename).read_text().splitlines():
        if line and not line.startswith("#"):
            _, name, *values = line.split()
            assert name not in table
            table[name] = tuple(map(float, values))
    return table


def encode(sequences):
    return np.array([list(s.encode("ascii")) for s in sequences], dtype=np.uint8)


def load():
    fasta = read_fasta()
    assay = read_table("all_tested.dat")
    score = read_table("all_tested_sb_dca.dat")
    by_seq = defaultdict(list)
    for name, pair in score.items():
        by_seq[fasta[name]].append(pair)
    groups = defaultdict(list)
    panel = {fasta["AZOARCUS"]}
    audit = Counter()
    with (SOURCES / "design_db.csv").open() as fh:
        for row in csv.DictReader(fh):
            family, condition = row["MODEL"], row["COND"]
            if condition != "T37C":
                audit["other_condition_rows"] += 1
                continue
            name, seq = row["SEQ_NAME"], row["SEQ"]
            if family == "CHI":
                panel.add(seq)
                audit["chi_rows"] += 1
                continue
            audit["generated_rows"] += 1
            fasta_name = name if name in fasta else name.split("__", 1)[0]
            assert fasta[fasta_name] == seq and len(seq) == 197, name
            if fasta_name != name:
                audit["assay_names_resolved_by_fasta_alias"] += 1
            selected, depth, activity = assay[name]
            assert np.allclose([selected, depth, activity],
                               [float(row[k] or "nan") for k in ("F_SEL", "F_REF", "ACTIVITY")],
                               atol=1e-10, rtol=1e-12, equal_nan=True), name
            family = "DCA" if family.startswith(("DCA T=", "DCA_T=")) else family
            groups[seq].append((name, family, selected, depth, activity, row["DCA"], row["SB"]))
    records = []
    for seq, rows in sorted(groups.items()):
        eligible = [r for r in rows if r[3] >= 5]
        audit["ineligible_rows"] += len(rows) - len(eligible)
        if not eligible:
            continue
        pairs = by_seq[seq]
        assert pairs and np.isfinite(pairs).all() and np.allclose(pairs, pairs[0], atol=1e-8, rtol=0)
        for name, _, selected, _, activity, dca, sb in eligible:
            available = bool(dca and sb and np.isfinite([float(dca), float(sb)]).all())
            if available:
                assert np.allclose([float(dca), float(sb)], pairs[0], atol=1e-8, rtol=0)
            if name not in score:
                audit["eligible_score_rows_rescued_by_genotype"] += 1
            audit["eligible_zero_selected_rows"] += selected == 0
            audit["eligible_1_to_4_selected_rows"] += 0 < selected < 5
            audit["eligible_missing_activity_with_selected_ge_5"] += selected >= 5 and not np.isfinite(activity)
        targets = [np.mean([r[2] >= 5 and r[4] >= th for r in eligible]) for th in THRESHOLDS]
        records.append((seq, {r[1] for r in rows}, median(r[3] for r in eligible), pairs[0], targets))
    seqs, memberships, depth, score, labels = zip(*records)
    audit.update({"generated_genotypes": len(groups), "eligible_genotypes": len(seqs),
                  "eligible_multifamily_genotypes": sum(len(m) > 1 for m in memberships),
                  "eligible_score_genotypes": len(score), "reference_panel_genotypes": len(panel)})
    return seqs, memberships, np.array(depth), np.array(score), np.array(labels).T, sorted(panel), fasta["AZOARCUS"], {k: int(v) for k, v in audit.items()}


def distances(query, reference):
    return np.rint(cdist(query, reference, metric="hamming") * query.shape[1]).astype(np.uint8)


def batches(size, step=128):
    for start in range(0, size, step):
        yield slice(start, min(start + step, size))


def nearest(query, reference):
    return np.concatenate([distances(query[part], reference).min(axis=1) for part in batches(len(query))])


def clusters(query):
    links = [np.nonzero(distances(query[part], query) <= 5) for part in batches(len(query))]
    edges_from = np.concatenate([r + part.start for part, (r, _) in zip(batches(len(query)), links)])
    edges_to = np.concatenate([c for _, c in links])
    graph = coo_matrix((np.ones(len(edges_to)), (edges_from, edges_to)), shape=(len(query), len(query)))
    return connected_components(graph, directed=False)[1]


def neighbors(query, reference, labels):
    statistics = []
    rankings = []
    k = min(20, len(reference))
    for part in batches(len(query)):
        distance = distances(query[part], reference)
        first = distance.min(axis=1)
        assert np.all(first > 0)
        kth = np.partition(distance, k - 1, axis=1)[:, k - 1]
        include = distance <= kth[:, None]
        count = include.sum(axis=1)
        rankings.append((include @ labels.T) / count[:, None])
        statistics.append(np.column_stack((
            first, (distance == first[:, None]).sum(axis=1),
            kth, count, (distance <= 5).sum(axis=1))))
    return np.concatenate(rankings).T, np.concatenate(statistics)


def fit(train, test, y):
    scaler = StandardScaler().fit(train)
    train_z = scaler.transform(train)
    test_z = scaler.transform(test)
    knots = np.quantile(train_z, [0.25, 0.5, 0.75], axis=0)
    x_train, x_test = [np.column_stack([x] + [np.maximum(0, x - knot) for knot in knots])
                       for x in (train_z, test_z)]
    weights = np.concatenate((1 - y, y))
    model = LogisticRegression(C=1.0, max_iter=2000).fit(
        np.tile(x_train, (2, 1)), np.repeat([0, 1], len(y)), sample_weight=weights)
    return model.decision_function(x_test)


def ranking(y, score, budget):
    assert np.isfinite(score).all()
    cutoff = np.partition(score, len(score) - budget)[-budget]
    above = score > cutoff
    tied = score == cutoff
    inclusion = above.astype(float) + tied * ((budget - above.sum()) / tied.sum())
    order = np.argsort(-score, kind="stable")
    ends = np.r_[np.flatnonzero(np.diff(score[order])), len(score) - 1]
    votes = np.cumsum(y[order])[ends]
    ap = np.dot(np.diff(votes, prepend=0), votes / (ends + 1)) / votes[-1]
    return float(inclusion @ y / budget), float(ap), inclusion


def interval(contribution, labels):
    centered = contribution - contribution.mean()
    sums = np.bincount(labels, weights=centered)
    if len(sums) < 2:
        return None, None
    se = np.sqrt((sums @ sums) * len(sums) / (len(sums) - 1))
    if se < 1e-14:
        return None, None
    point = contribution.sum()
    return [(point - z * se, point + z * se) for z in (norm.ppf(.975), norm.ppf(1 - .025 / 63))]


def classify(ceiling_gap, bounds):
    if ceiling_gap < MARGIN - 1e-12:
        return "ceiling_limited"
    if bounds is not None and bounds[0] >= MARGIN:
        return "supported"
    if bounds is not None and bounds[1] < MARGIN:
        return "below_margin"
    return "indeterminate"


def analyze():
    seq, memberships, depth, score, labels, panel, azo, audit = load()
    discordant = np.flatnonzero((labels[0] > 0) & (labels[0] < 1))
    assert len(discordant) == 1 and labels[0, discordant[0]] == 0.5
    all_labels = np.vstack([labels, labels[0], labels[0]])
    all_labels[3, discordant] = 0
    all_labels[4, discordant] = 1
    x = encode(seq)
    d = np.column_stack((nearest(x, encode(panel)), nearest(x, encode([azo]))))
    base = np.column_stack((d, np.log1p(depth)))
    design = {"base": base, "augmented": np.column_stack((base, score)),
              "distance": d, "depth": base[:, 2:3], "no_depth_augmented": np.column_stack((d, score))}
    result = {"audit": audit, "folds": {}, "majority": {}}
    predictions = {}
    for family in FOLDS:
        test = np.array([family in m for m in memberships])
        train = ~test
        related = next((group for group in RELATED if family in group), {family})
        related_train = np.array([not bool(m & related) for m in memberships])
        assert not (test & related_train).any()
        n = int(test.sum())
        budget = (n + 9) // 10
        test_seq = [s for s, included in zip(seq, test) if included]
        fingerprint = hashlib.sha256("\n".join(test_seq).encode()).hexdigest()
        cluster = clusters(x[test])
        training_knn, support = neighbors(x[test], x[train], all_labels[:, train])
        if np.array_equal(train, related_train):
            related_knn, related_support = training_knn[0], support
        else:
            out, related_support = neighbors(x[test], x[related_train], all_labels[:1, related_train])
            related_knn = out[0]
        result["folds"][family] = fold = {
            "n": n, "budget": budget, "test_sha256": fingerprint, "train": int(train.sum()),
            "related_train": int(related_train.sum()), "clusters": int(cluster.max() + 1),
            "largest_cluster": int(np.bincount(cluster).max()), "scenarios": {},
            "neighbor_support": {}, "strata": []}
        predictions[family] = {"cluster": cluster, "support": support, "related_support": related_support,
                               "depth": depth[test], "labels": all_labels[:, test]}
        stats = ("nearest_distance", "nearest_tie_count", "twentieth_distance",
                 "included_count", "count_within_five")
        for split, values in (("primary", support), ("related", related_support)):
            fold["neighbor_support"][split] = {
                key: dict(zip(("min", "p10", "median", "p90", "max"),
                              np.percentile(values[:, i], (0, 10, 50, 90, 100)).tolist()))
                for i, key in enumerate(stats)}
            fold["neighbor_support"][split]["fewer_than_20_within_five"] = int((values[:, 4] < 20).sum())

        cached = {}
        for scenario, label_index in zip(SCENARIOS, (0, 0, 0, 1, 2, 3, 4)):
            group = scenario == "related"
            training = related_train if group else train
            y = all_labels[label_index, test]
            ceiling = float(np.sort(y)[-budget:].sum() / budget)
            scores = {}
            main = "no_depth_augmented" if scenario == "no_depth" else "augmented"
            names = ("distance", main) if scenario == "no_depth" else ("base", main, "distance", "depth")
            for name in names:
                key = (name, group and not np.array_equal(train, related_train), label_index)
                if key not in cached:
                    cached[key] = fit(design[name][training], design[name][test], all_labels[label_index, training])
                scores[name] = cached[key]
            if scenario != "no_depth":
                scores.update({"DCA": -score[test, 0], "SB": -score[test, 1],
                               "neighbor": related_knn if group else training_knn[label_index]})
            values = {name: ranking(y, pred, budget) for name, pred in scores.items()}
            comparisons = {}
            for name, (p, ap, inclusion) in values.items():
                comparison = {"precision": p, "average_precision": ap, "coverage": len(inclusion),
                              "headroom": ceiling - p}
                if name != main:
                    diff = (values[main][2] - inclusion) * y / budget
                    pointwise, simultaneous = interval(diff, cluster)
                    comparison.update({"gain": float(diff.sum()), "ap_gain": values[main][1] - ap,
                                       "pointwise": pointwise, "simultaneous": simultaneous,
                                       "decision": classify(ceiling - p, simultaneous)})
                comparisons[name] = comparison
            fold["scenarios"][scenario] = {"positive_votes": float(y.sum()), "prevalence": float(y.mean()),
                                          "attainable": ceiling, "rankings": comparisons}
            for name, pred in scores.items():
                predictions[family][f"{scenario}__{name}"] = pred
            if scenario == "primary":
                for low, high in ((5, 100), (100, 1000), (1000, np.inf)):
                    mask = (depth[test] >= low) & (depth[test] < high)
                    strata = {"min_depth": low, "max_exclusive": high if np.isfinite(high) else None,
                              "n": int(mask.sum()), "positive_votes": float(y[mask].sum()), "rankings": {}}
                    for name, (_, _, inclusion) in values.items():
                        slots = inclusion[mask].sum()
                        votes = inclusion[mask] @ y[mask]
                        item = {"slots": float(slots), "positive_votes_selected": float(votes),
                                "selected_precision": float(votes / slots) if slots else None}
                        if name != main:
                            item["gain_contribution"] = float((values[main][2][mask] @ y[mask] - votes) / budget)
                        strata["rankings"][name] = item
                    fold["strata"].append(strata)
        print(f"Completed {family}", flush=True)
    for scenario in SCENARIOS:
        main = "no_depth_augmented" if scenario == "no_depth" else "augmented"
        ranks = [fold["scenarios"][scenario]["rankings"] for fold in result["folds"].values()]
        comparisons = {}
        references = [name for name in ranks[0] if name != main]
        failures = {"below_margin", "ceiling_limited"}
        for name in [*references, "all"]:
            groups = [[r[k] for k in (references if name == "all" else [name])] for r in ranks]
            observed = sum(all(x["gain"] >= MARGIN - 1e-12 for x in group) for group in groups)
            supported = sum(all(x["decision"] == "supported" for x in group) for group in groups)
            possible = sum(all(x["decision"] not in failures for x in group) for group in groups)
            comparisons[name] = {"observed": observed, "supported": supported, "possible": possible,
                                 "median_gain": float(np.median([min(x["gain"] for x in g) for g in groups])),
                                 "decision": "supported" if supported >= 5 else
                                 "ruled_out" if possible < 5 else "indeterminate"}
        result["majority"][scenario] = comparisons
    return result, predictions


if __name__ == "__main__":
    result, predictions = analyze()
    (ROOT / "results.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    np.savez_compressed(ROOT / "rankings.npz",
                        **{f"{f}__{key}": value for f, rows in predictions.items() for key, value in rows.items()})
