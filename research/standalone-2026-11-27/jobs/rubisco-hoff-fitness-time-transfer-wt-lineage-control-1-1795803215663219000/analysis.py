"""Depth-standardized WT barcode control. Python 3.9+, standard library."""
import csv
import hashlib
import json
from collections import Counter, defaultdict
from math import log, sqrt
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / 'sources'
PARTITIONS = 32
POOLS = 16


def load():
    channels = defaultdict(dict)
    for row in csv.DictReader((SOURCES / 'samples.csv').open()):
        if row['condition'] == 'CL_N2':
            channels[int(row['replicate'])][float(row['time'])] = 'sample' + row['sample'][5:]
    samples = [list(dict(sorted(channel.items())).values()) for _, channel in sorted(channels.items())
               if sorted(channel) == [0, 3.7, 8.6, 10.1]]
    assert len(samples) == 7 and len(set(sum(samples, []))) == 28
    rows = csv.reader((SOURCES / 'all_counts.tsv').open(), delimiter='\t')
    header = next(rows)
    columns = [header.index(name) for name in sum(samples, [])]
    wt, mutant = {}, [defaultdict(lambda: [0] * 28) for _ in range(2)]
    for row in rows:
        barcode, label = row[:2]
        values = [int(row[col]) for col in columns]
        arm = hashlib.sha256(barcode.encode()).digest()[0] % 2
        if label == 'WT':
            wt[barcode] = values
        add(mutant[arm][label], values)
    return samples, wt, mutant


def add(total, counts):
    for i, n in enumerate(counts):
        total[i] += n


def partition(wt, seed):
    sides = [{key: [0] * 28 for key in ['WT', *range(POOLS)]} for _ in range(2)]
    for barcode, counts in wt.items():
        arm, reference, pool = hashlib.sha256(f'{seed}:{barcode}'.encode()).digest()[:3]
        add(sides[arm % 2]['WT' if reference % 4 == 0 else pool % POOLS], counts)
    return sides


def observations(totals):
    folds = []
    for i in range(0, 28, 4):
        refs = totals['WT'][i:i+4]
        rows = {}
        for key, counts in totals.items():
            a, b, c, d = counts[i:i+4]
            if key == 'WT' or min(a, c) < 25:
                continue
            early = log((b+.5)*(refs[0]+.5)/((a+.5)*(refs[1]+.5))) * 1.5 / 3.7
            late = log((d+.5)*(refs[2]+.5)/((c+.5)*(refs[3]+.5)))
            depth = log(min(a, c))
            features = (1, early, early**2, depth, log(c), early*depth)
            rows[key] = (features, late, (a, c))
        folds.append(rows)
    return folds


def fit(x, y):
    width = len(x[0])
    matrix = [[sum(v[i]*v[j] for v in x) for j in range(width)] +
              [sum(v[i]*target for v, target in zip(x, y))] for i in range(width)]
    for i in range(width):
        pivot = max(range(i, width), key=lambda j: abs(matrix[j][i]))
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        divisor = matrix[i][i]
        matrix[i] = [v/divisor for v in matrix[i]]
        for j in range(width):
            if i != j:
                factor = matrix[j][i]
                matrix[j] = [a-factor*b for a, b in zip(matrix[j], matrix[i])]
    return lambda v: sum(a*b for a, b in zip(v, (row[-1] for row in matrix)))


def cell(depths):
    return tuple(sum(value >= edge for edge in (50, 100, 200)) for value in depths)


def score(sides):
    arms = []
    for target, source in (sides, sides[::-1]):
        folds = []
        for held, test in enumerate(target):
            training = [row for i, fold in enumerate(source) if i != held for row in fold.values()]
            x, y, _ = zip(*training)
            flex = fit(x, y)
            depth = fit([v[3:5] + (1,) for v in x], y)
            histories = []
            for arm in (target, source):
                history = defaultdict(list)
                for i, fold in enumerate(arm):
                    if i != held:
                        for key, (v, value, _) in fold.items():
                            history[key].append((value-flex(v), value))
                histories.append(history)
            output = []
            for key, (v, value, depths) in test.items():
                same, other = (h[key] for h in histories)
                if min(len(same), len(other)) < 2:
                    continue
                error = value-flex(v)
                own, cross = (mean(pair[0] for pair in hist) for hist in (same, other))
                output.append((cell(depths), error, own, cross, {
                    'zero': value, 'constant': value-v[1], 'flexible': error,
                    'depth_only': value-depth(v[3:5] + (1,)),
                    'same_quarter': error-own/4, 'disjoint_quarter': error-cross/4,
                    'same_late_mean': value-mean(pair[1] for pair in same),
                    'disjoint_late_mean': value-mean(pair[1] for pair in other),
                }))
            folds.append(output)
        arms.append(folds)
    return arms


def metrics(rows, target):
    counts = Counter(row[0] for row in rows)
    selected = [row for row in rows if row[0] in target]
    if not selected:
        return None
    w = [target[row[0]]/counts[row[0]] for row in selected]
    norm = sum(w)

    def avg(values):
        return sum(a*b for a, b in zip(w, values))/norm

    def corr(x, y):
        a, b = avg(x), avg(y)
        scale = sqrt(avg((u-a)**2 for u in x)*avg((v-b)**2 for v in y))
        return avg((u-a)*(v-b) for u, v in zip(x, y))/scale if len(x) > 1 and scale else None

    error, own, cross, losses = zip(*(row[1:] for row in selected))
    return {'n': len(selected),
            'same_r': corr(error, own), 'disjoint_r': corr(error, cross),
            'rmse': {key: sqrt(avg(row[key]**2 for row in losses)) for key in losses[0]}}


def compare(wt, mutant):
    records = []
    for w_arm, m_arm in zip(wt, mutant):
        for w_rows, m_rows in zip(w_arm, m_arm):
            support = {row[0] for row in w_rows}
            dist = Counter(row[0] for row in m_rows if row[0] in support)
            records.append({'mutant_matched_fraction': sum(dist.values())/len(m_rows),
                            'cells': len(dist), 'wt': metrics(w_rows, dist),
                            'mutant': metrics(m_rows, dist)})
    return records


def run():
    samples, wt, mutant = load()
    m = score([observations(side) for side in mutant])
    folds = [compare(score([observations(side) for side in partition(wt, seed)]), m)
             for seed in range(PARTITIONS)]
    return {'samples': samples, 'wt_rows': len(wt), 'pools_per_arm': POOLS, 'partitions': folds}


if __name__ == '__main__':
    (ROOT / 'results.json').write_text(json.dumps(run(), indent=2, sort_keys=True) + '\n')
