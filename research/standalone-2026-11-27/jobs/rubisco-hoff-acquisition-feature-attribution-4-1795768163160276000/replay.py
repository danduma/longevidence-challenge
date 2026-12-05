"""Replay the archive's greedy policy and gate the representation swap on trace agreement."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler

from geometry_gate import analyze
from archive_data import archive_data
from sources import active_learning_sim as sim


def weights(meta):
    def numeric(key):
        if key not in meta:
            return np.full(len(meta), np.nan)
        return pd.to_numeric(meta[key], errors='coerce').to_numpy()

    barcodes = [numeric('hoff_n_barcodes_' + condition) for condition in ('O2', 'N2')]
    counts = [np.maximum(np.where(np.isfinite(a), a, 1), 1) for a in barcodes]
    errors = [numeric('hoff_lfcSE_last_mean_' + condition) for condition in ('O2', 'N2')]
    if any(np.isfinite(a).any() for a in errors):
        filled = [np.where(np.isfinite(a), a, np.nanmedian(a) if np.isfinite(a).any() else 1)
                  for a in errors]
        precision = 1 / (filled[0] ** 2 + filled[1] ** 2 + 1e-6)
        precision /= np.nanmedian(precision) + 1e-12
    else:
        precision = np.ones(len(meta))
    w = np.log1p(np.minimum(*counts)) * precision
    w = np.where(np.isfinite(w), w, 1)
    return np.clip(w / (w.mean() + 1e-12), .25, 4).astype(np.float32)


def indicators(meta):
    mutations = [identifier[5:].split(',') if identifier != 'HOFF|WT' else []
                 for identifier in meta.variant_id]
    reference, = meta.loc[meta.variant_id == 'HOFF|WT', 'aa_sequence']
    for sequence, tokens, depth in zip(meta.aa_sequence, mutations, meta.n_mut):
        assert len(sequence) == len(reference)
        by_sequence = {f'{wt}{i}{aa}' for i, (wt, aa) in enumerate(zip(reference, sequence), 1) if aa != wt}
        assert by_sequence == set(tokens) and len(tokens) == depth
    keys = sorted({token for tokens in mutations for token in tokens})
    columns = {key: i for i, key in enumerate(keys)}
    matrix = np.zeros((len(meta), len(keys)), dtype=np.float32)
    for i, tokens in enumerate(mutations):
        matrix[i, [columns[token] for token in tokens]] = 1
    depths = meta.n_mut.to_numpy(dtype=np.float32)
    return np.column_stack((matrix, StandardScaler().fit_transform(np.column_stack((depths, depths ** 2)))))


def run(x, geometry, truth, threshold, w, offset, reps, rounds, threads, fixed_horizon=False):
    sim.hash = lambda strategy: offset
    config = sim.SimConfig(n_reps=reps, max_rounds=rounds)
    if fixed_horizon:
        config.novelty_patience = rounds + 1
    learner = sim.XGBConfig(pca_dim=64, reg_lambda=10, nthread=threads)
    return sim.simulate('HOFF', x, geometry, truth[:, 0], np.ones(len(x), dtype=bool),
                        ['greedy'], config, learner, w, truth[:, 1], learner, w, threshold)


def load_features(path, meta):
    with np.load(path, allow_pickle=False) as cached:
        assert np.array_equal(cached['ids'], meta.variant_id.to_numpy())
        raw = cached['emb']
    assert raw.shape == (len(meta), 1280) and np.isfinite(raw).all()
    return sim.build_features_from_embeddings(raw, meta, 64, True)


def validate_trace(reconstructed, rows):
    archived = pd.DataFrame([row for row in rows if row['dataset'] == 'HOFF' and row['strategy'] == 'greedy'])
    assert len(reconstructed) == len(archived)
    for key in ('rep', 'round', 'n_assayed', 'low_novelty_streak', 'best_so_far',
                'recovery_top_1pct', 'recovery_top_5pct'):
        np.testing.assert_allclose(reconstructed[key], pd.to_numeric(archived[key]), atol=1e-7, rtol=0,
                                   equal_nan=True, err_msg=key)
    for key in ('novelty_median', 'baseline_novelty'):
        np.testing.assert_allclose(reconstructed[key], pd.to_numeric(archived[key]), atol=1e-4, rtol=1e-5,
                                   equal_nan=True, err_msg=key)
    assert reconstructed.stop_reason.tolist() == archived.stop_reason.tolist()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--embeddings', type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--offset', type=int)
    mode.add_argument('--screen-offsets', nargs=2, type=int, metavar=('START', 'STOP'),
                      help='Screen offsets in [START, STOP) against the first greedy batch')
    parser.add_argument('--threads', type=int, default=16)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--diagnostic', action='store_true', help='One-start indicator smoke run')
    args = parser.parse_args()
    rows, truth, threshold, traces = archive_data()
    meta = pd.DataFrame(rows)
    meta['n_mut'] = pd.to_numeric(meta.n_mut)
    w = weights(meta)
    x = indicators(meta)
    if args.diagnostic:
        arm = run(x, x, truth, threshold, w, args.offset, 1, 25, args.threads, fixed_horizon=True)
        payload = {'status': 'indicator_only_arbitrary_offset', 'offset': args.offset,
                   'indicator_columns_including_depth': x.shape[1],
                   'nonunit_weights': int(np.count_nonzero(w != 1)),
                   'final': arm.iloc[-1][['n_assayed', 'recovery_top_5pct', 'best_so_far']].to_dict()}
    else:
        if args.embeddings is None:
            parser.error('--embeddings is required for the gated comparison')
        geometry_gate = analyze(args.embeddings)['archives'][0]
        if geometry_gate['first_embedding_mismatch'] is not None:
            raise SystemExit(f"Manifest random novelty mismatch (rep, round, replayed, archived): "
                             f"{geometry_gate['first_embedding_mismatch']}")
        features = load_features(args.embeddings, meta)
        if args.screen_offsets:
            start, stop = args.screen_offsets
            if not 0 <= start < stop <= 10000:
                parser.error('expected 0 <= START < STOP <= 10000')
            first_batch = [row for row in traces[0] if row['rep'] == '0'
                           and int(row['round']) <= 1]
            candidates = []
            for offset in range(start, stop):
                trial = run(features.X_model, features.X_novel, truth, threshold, w,
                            offset, 1, 1, args.threads)
                try:
                    validate_trace(trial, first_batch)
                except AssertionError:
                    continue
                candidates.append(offset)
            payload = {'status': 'first_greedy_batch_only', 'tested_range': [start, stop],
                       'candidate_offsets': candidates}
            args.output.write_text(json.dumps(payload, indent=2) + '\n')
            return
        embedding = run(features.X_model, features.X_novel, truth, threshold, w, args.offset,
                        10, 25, args.threads)
        validate_trace(embedding, traces[0])
        indicator = run(x, features.X_novel, truth, threshold, w, args.offset,
                        10, 25, args.threads)
        assert set(embedding.groupby('rep').n_assayed.last()) == {1400}
        assert set(indicator.groupby('rep').n_assayed.last()) == {1400}
        hits = lambda table: np.rint(80 * table.groupby('rep').recovery_top_5pct.last().to_numpy()).astype(int)
        hits_embedding, hits_indicator = hits(embedding), hits(indicator)
        payload = {'hits_embedding': hits_embedding.tolist(), 'hits_indicator': hits_indicator.tolist(),
                   'paired_mean_difference': float(np.mean(hits_embedding - hits_indicator))}
    args.output.write_text(json.dumps(payload, indent=2) + '\n')


if __name__ == '__main__':
    main()
