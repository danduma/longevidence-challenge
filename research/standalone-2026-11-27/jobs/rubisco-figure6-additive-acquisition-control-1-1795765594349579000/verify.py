"""Independently replay the additive arm with centered ridge solved by LSQR."""
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
if __name__ == "__main__" and sys.prefix == sys.base_prefix:
    try:
        import scipy
    except ImportError:
        import os
        for python in (ROOT / ".venv/bin/python", ROOT / ".venv/Scripts/python.exe"):
            if python.is_file():
                os.execv(str(python), [str(python), str(Path(__file__).resolve())])
        raise SystemExit("Install the packages in requirements.txt in your active Python.")

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, lsqr

def main():
    source = ROOT / "sources"
    archive_path = source / "version3.zip"
    assert sha256(archive_path.read_bytes()).hexdigest() == (
        "77e277116975a59edc1517fba84cd82177a6c480cbafd41123ac6d46028f83a7"
    )
    with ZipFile(archive_path) as archive:
        def read_copy(suffix, local):
            member, = [n for n in archive.namelist() if n.endswith("/" + suffix)]
            data = archive.read(member)
            assert data == (source / local).read_bytes()
            return data

        data = read_copy("code/AI_CHEM_code/rubisco_datasets_merged.csv",
                         "rubisco_datasets_merged.csv")
        trace_data = read_copy("results/results_active_learning_pubready/active_learning_rounds.csv",
                               "manifest_active_learning_rounds.csv")
        constraints = json.loads(read_copy(
            "results/results_active_learning_pubready/hoff_constraint_threshold.json",
            "manifest_hoff_constraint_threshold.json"))
        read_copy("code/AI_CHEM_code/active_learning_sim.py", "active_learning_sim.py")
    rows = {}
    wt = None
    threshold = constraints["constraint_threshold"]
    for r in csv.DictReader(io.StringIO(data.decode())):
        if r["dataset_id"] != "HOFF" or r["has_stop"] == "True":
            continue
        y = tuple(float(r[k] or "nan") for k in ("hoff_delta_O2_minus_N2", "hoff_fitness_N2"))
        if not np.isfinite(y).all():
            continue
        assert abs(float(r["hoff_fitness_O2"]) - y[1] - y[0]) < 1e-12
        assert r["variant_id"] not in rows
        rows[r["variant_id"]] = (r["aa_sequence"], y)
        if r["n_mut"] == "0":
            assert wt is None and y[1] - constraints["n2_margin"] == threshold
            wt = r["aa_sequence"]

    sequences, values = zip(*(rows[k] for k in sorted(rows)))
    y = np.array(values, dtype=np.float32)
    features = []
    col = {}
    for seq, variant in zip(sequences, sorted(rows)):
        assert len(wt) == len(seq)
        changes = [(j, aa) for j, aa in enumerate(seq) if wt[j] != aa]
        assert len(changes) == (0 if variant.endswith("|WT") else len(variant.split(",")))
        features.append([col.setdefault(change, len(col)) for change in changes])
    indices = [c for row in features for c in row]
    x = csr_matrix((np.ones(len(indices)), indices,
                    np.r_[0, np.cumsum([len(r) for r in features])]),
                   shape=(len(y), len(col)))
    feasible = np.flatnonzero(y[:, 1] >= threshold)
    sets = {}
    for p in (1, 5):
        k = (p * len(feasible) + 99) // 100
        ordered = sorted(feasible, key=lambda i: y[i, 0], reverse=True)
        assert y[ordered[k-1], 0] != y[ordered[k], 0]
        sets[p] = set(ordered[:k])
    archived = {(int(r["rep"]), r["strategy"], int(r["round"])): r
                for r in csv.DictReader(io.StringIO(trace_data.decode())) if r["dataset"] == "HOFF"}
    saved = json.loads((ROOT / "results.json").read_text())
    assert len(saved["pairs"]) == 10
    assert (saved["pool"], saved["feasible"], saved["top_5pct"], saved["threshold"]) == (
        len(y), len(feasible), len(sets[5]), threshold)
    assert saved["uniform_expected_hits"] == 1400 * len(sets[5]) / len(y)
    for rep, row in enumerate(saved["pairs"]):
        initial = np.random.Generator(np.random.PCG64(100000 + rep)).choice(
            np.arange(len(y)), size=200, replace=False)
        init = set(initial.tolist())
        assert row["rep"] == rep
        for arm in {arm for _, arm, _ in archived}:
            start = archived[rep, arm, 0]
            assert int(start["n_assayed"]) == 200
            assert float(start["best_so_far"]) == max(float(y[i, 0]) for i in init if i in feasible)
            for p, hits in sets.items():
                assert float(start[f"recovery_top_{p}pct"]) == len(init & hits)/len(hits)
        for arm in ("greedy", "random"):
            end = archived[rep, arm, 25]
            assert end["n_assayed"] == "1400"
            assert float(end["recovery_top_5pct"]) == row["archived_" + arm]/len(sets[5])
        assert float(archived[rep, "greedy", 25]["best_so_far"]) == row["archived_greedy_best"]
        additional = np.random.default_rng(900000 + rep).choice(
            sorted(set(range(len(y))) - init), 1200, replace=False)
        assert row["fresh_random"] == len((init | set(additional)) & sets[5])

        for alpha in (1.0, 0.1, 10.0):
            sampled = init.copy()
            fallbacks = 0
            for _ in range(25):
                train = sorted(sampled)
                measured = y[train].astype(float)
                tx = x[train]
                center = np.asarray(tx.mean(axis=0)).ravel()
                operator = LinearOperator(
                    tx.shape, dtype=float,
                    matvec=lambda b: tx @ b - center @ b,
                    rmatvec=lambda v: tx.T @ v - center * np.sum(v))
                means = measured.mean(axis=0)
                coefficients = np.column_stack([
                    lsqr(operator, endpoint - mean, damp=np.sqrt(alpha),
                         atol=1e-14, btol=1e-14, iter_lim=2000)[0]
                    for endpoint, mean in zip(measured.T, means)
                ])
                pool = np.array(sorted(set(range(len(y))) - sampled))
                preds = np.round(x[pool] @ coefficients + means - center @ coefficients, 8)
                admitted = np.flatnonzero(preds[:, 1] >= threshold)
                if len(admitted) < 48:
                    fallbacks += 1
                    admitted = np.argsort(-preds[:, 1], kind="stable")[:144]
                order = np.lexsort((pool[admitted], -preds[admitted, 0]))
                sampled.update(pool[admitted[order[:48]]])
            assert len(sampled) == 1400
            hits = len(sampled & sets[5])
            assert row[str(alpha)] == {
                "hits": hits, "fallback_rounds": fallbacks,
                "best_feasible": max(float(y[i, 0]) for i in sampled.intersection(feasible)),
                "embedding_minus_additive": row["archived_greedy"] - hits,
            }, (rep, alpha, row[str(alpha)], hits, fallbacks)
    print("Verified 30 additive campaigns and ten paired archived greedy and random endpoints.")

if __name__ == "__main__":
    main()
