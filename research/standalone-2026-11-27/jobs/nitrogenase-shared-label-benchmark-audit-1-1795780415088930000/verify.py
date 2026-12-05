"""Read the pinned releases as data and verify the audit with the standard library."""
import ast
import csv
import hashlib
import itertools
import json
import math
import statistics
import struct
import sys
import xml.etree.ElementTree as ET
import zipfile
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / 'sources'


def table(name, title=False, encoding='utf-8'):
    with (SOURCE / name).open(encoding=encoding, newline='') as stream:
        if title:
            next(stream)
        return list(csv.DictReader(stream))


def sheets():
    with zipfile.ZipFile(SOURCE / 'carmna-literature.xlsx') as book:
        strings = [''.join(x.itertext()) for x in ET.fromstring(book.read('xl/sharedStrings.xml'))]
        assert [s.get('name') for s in ET.fromstring(book.read('xl/workbook.xml')).findall('.//{*}sheet')] == ['Sheet1', 'Sheet2']
        for number in (1, 2):
            cells = {}
            for cell in ET.fromstring(book.read(f'xl/worksheets/sheet{number}.xml')).findall('.//{*}c'):
                value = cell.findtext('{*}v')
                cells[cell.get('r')] = strings[int(value)] if cell.get('t') == 's' else value
            yield cells


def aggregate(raw):
    tokens = raw.split('/')
    centers = [F(t.split('±')[0].strip()) if t.strip() else None for t in tokens]
    present = [v for v in centers if v is not None]
    nonzero = [v for v in present if v != 0]
    return {
        'centers': [str(x) if x is not None else None for x in centers],
        'zeros': present.count(0), 'blanks': centers.count(None),
        'sum': str(sum(present)),
        'all_mean': str(statistics.mean(present)),
        'nonzero_mean': str(statistics.mean(nonzero)),
        'all_median': str(statistics.median(present)),
        'nonzero_median': str(statistics.median(nonzero)),
    }


def numeric_array(name, dtype, fmt, count):
    data = (SOURCE / name).read_bytes()
    assert data[:8] == b'\x93NUMPY\x01\x00'
    offset = 10 + int.from_bytes(data[8:10], 'little')
    assert ast.literal_eval(data[10:offset].decode('ascii')) == {
        'descr': dtype, 'fortran_order': False, 'shape': (count,)
    }
    return [x for x, in struct.iter_unpack(fmt, data[offset:])]


def partition(edition, size):
    parts = []
    for split in ('train', 'test'):
        key = split + '_index'
        parts.append([int(r[key]) for r in table(f'{edition}-{split}.csv')])
    assert sorted(parts[0] + parts[1]) == list(range(size))
    return parts


def rounded_counts(metric, denominator):
    value = F(metric)
    tolerance = F(1, 2 * 10 ** len(metric.partition('.')[2]))
    return [n for n in range(denominator + 1) if abs(F(n, denominator) - value) < tolerance]


def bounds(p, n, removed):
    root = ET.parse(SOURCE / 'nf-paper.xml')
    tab, = [x for x in root.findall('.//table-wrap') if x.findtext('label') == 'Table 6.']
    records = [[''.join(c.itertext()).strip() for c in row] for row in tab.findall('.//tr')]
    metrics = {r[0]: dict(zip(records[0][1:], r[1:])) for r in records[1:]}
    assert list(metrics) == ['Carmna', 'NFEmbed-C']
    release, = table('classification-results.csv')
    assert all(release[k] == v for k, v in metrics['NFEmbed-C'].items())
    models = {}
    for name, metric in metrics.items():
        tp, = rounded_counts(metric['SN'], p)
        tn, = rounded_counts(metric['SP'], n)
        fp, fn = n - tn, p - tp
        implied = {
            'BACC': (tp/p + tn/n)/2, 'ACC': (tp+tn)/(p+n),
            'PREC': tp/(tp+fp), 'F1': 2*tp/(2*tp+fp+fn),
            'MCC': (tp*tn-fp*fn)/math.sqrt((tp+fp)*(tp+fn)*(tn+fp)*(tn+fn)),
        }
        for key, value in implied.items():
            digits = len(metric[key].partition('.')[2])
            assert f'{value:.{digits}f}' == metric[key]
        # With a separating score threshold, TP/TN wins are forced and FN/FP
        # losses are forced. Within each threshold block any integer win
        # count from zero to the number of positive-negative pairs is possible.
        auc_wins = [w for w in rounded_counts(metric['AUC'], p*n)
                    if tp*tn <= w <= tp*tn + tp*fp + fn*tn]
        assert auc_wins
        models[name] = {'tp': tp, 'tn': tn, 'fp': fp, 'fn': fn,
                        'removed_tp_range': [max(0, tp-(p-removed)), min(tp, removed)],
                        'feasible_strict_rank_auc_wins': auc_wins}
    car, nf = models.values()
    retained = p - removed
    def delta(nf_removed, car_removed):
        return (F(nf['tp'] - nf_removed - car['tp'] + car_removed, retained)
                + F(nf['tn'] - car['tn'], n)) / 2

    # Independent check by brute force over all prediction patterns on the
    # excluded rows, permitting both models to predict on the same seven rows.
    masks = list(itertools.product((0, 1), repeat=removed))
    counts = {}
    for name, model in models.items():
        counts[name] = {sum(mask) for mask in masks if 0 <= model['tp'] - sum(mask) <= retained}
    values = {delta(a, b) for a, b in itertools.product(counts['NFEmbed-C'], counts['Carmna'])}
    nf_low, nf_high = nf['removed_tp_range']
    car_low, car_high = car['removed_tp_range']
    endpoints = [(nf_high, car_low), (nf_low, car_high)]
    assert list(map(lambda pair: delta(*pair), endpoints)) == [min(values), max(values)]
    assert [min(values), max(values)] == [F(-1, 32), F(5, 64)]
    return {
        'table6': metrics, 'confusion_counts': models,
        'remaining_positive': retained, 'remaining_negative': n,
        'endpoint_removed_tp_pairs_nfembed_carmna': endpoints,
        'attainable_difference_pp': [float(100*x) for x in sorted(values)],
    }


def verify_pins():
    releases = {
        'nf-pinned-tree.json': ('2af3dfa75ed9f44bacb2270c6f263dd049074aed', {
            'nf-main.csv': 'Dataset/Main Dataset.csv',
            'nf-lit.csv': 'Dataset/Data from Literature.csv',
            'nf-train.csv': 'Dataset/train_index.csv',
            'nf-test.csv': 'Dataset/test_index.csv',
            'nf-class.py': 'testing/classification/main.py',
            'classification-results.csv': 'testing/classification/results.csv',
            'classification-y_test.npy': 'testing/classification/y_test.npy',
            'regression-y_test.npy': 'testing/regression/y_test.npy',
        }),
        'carmna-tree.json': ('6a1401f8df6184c8c4a9e97e3d68304a6fbf3b66', {
            'carmna-main.csv': 'Data/dataset.csv',
            'carmna-literature.xlsx': 'Data/Data_literature.xlsx',
            'carmna-train.csv': 'Data/train_index.csv',
            'carmna-test.csv': 'Data/test_index.csv',
            'carmna-classify.py': 'code/classification/train_svm.py',
        }),
    }
    for name, (commit, paths) in releases.items():
        tree = json.loads((SOURCE / name).read_text())
        assert tree['sha'] == commit
        blobs = {node['path']: node['sha'] for node in tree['tree']}
        for local, remote in paths.items():
            data = (SOURCE / local).read_bytes()
            blob = hashlib.sha1(f'blob {len(data)}\0'.encode() + data).hexdigest()
            assert blob == blobs[remote], local


def recompute():
    verify_pins()
    lit, workbook = sheets()
    source = [lit[f'{c}1221'] for c in 'ABCDEF']
    assert source[0] == 'Nostoc sp.' and 'Hrčková' in source[-1]
    assert 'per g fresh biomass' in source[2] and source[4] == 'nmol/mg/h'
    literature = table('nf-lit.csv', title=True)
    matches = [i for i, r in enumerate(literature, 3) if list(r.values()) == source]
    assert len(matches) == 1
    aggregation = aggregate(source[1])
    assert (len(aggregation['centers']), aggregation['zeros'], aggregation['blanks']) == (25, 6, 0)
    assert round(F(aggregation['nonzero_mean']), 3) == F(source[3])
    assert F(aggregation['all_mean']) == F('84.24')
    # Same-citation control includes a trailing empty field in the released list.
    controls = []
    for cell, citation in lit.items():
        if not cell.startswith('F') or citation != source[-1]:
            continue
        line = cell[1:]
        cells = [lit[c + line] for c in 'ABCDE']
        control = aggregate(cells[1])
        controls.append({'row': int(line), 'species': cells[0], 'released': cells[3], **control})
    assert any(c['blanks'] for c in controls)
    nf = table('nf-main.csv', title=True)
    car = table('carmna-main.csv', encoding='latin1')
    assert len(nf) == len(car) == 402
    train, test = partition('nf', len(nf))
    assert [train, test] == partition('carmna', len(car))
    labels = numeric_array('classification-y_test.npy', '<i8', '<q', len(test))
    log_targets = numeric_array('regression-y_test.npy', '<f8', '<d', len(test))
    assert [int(nf[i]['Label_classification']) for i in test] == labels
    errors = []
    focal = []
    triplets = set()
    for i, (r, c) in enumerate(zip(nf, car)):
        assert i + 1 == int(r['Number']) == int(c['Dataset Name'])
        assert r['Label_classification'] == c['label_classification']
        target = math.log10(float(r['Label_regression'].replace(',', '')) + 2)
        errors.append(abs(target - float(c['label_regression'])))
        if i in test:
            assert abs(target - log_targets[test.index(i)]) < 5e-10
        if [r['Species'], r['Label_regression']] != [source[0], source[3]]:
            continue
        columns = 'ABEFGHIJ'
        headers = [workbook[f'{col}2'] for col in columns]
        assert [workbook[f'{col}{i+3}'] for col in columns] == [r[h] for h in headers]
        triplet = tuple(r['Sequence_nif'+gene] for gene in 'DHK')
        triplets.add(triplet)
        assert r['Label_classification'] == '1'
        focal.append({'id': i+1, 'index': i, 'sheet2_row': i+3,
                      'genome': r['Genome'], 'triplet_sha256_D_H_K':
                      hashlib.sha256('\n'.join(triplet).encode('ascii')).hexdigest(),
                      'split': 'test' if i in test else 'train',
                      'test_array_offset': test.index(i) if i in test else None,
                      'nfembed_regression': r['Label_regression'],
                      'carmna_regression': c['label_regression'], 'class': 1})
    assert max(errors) < 5e-10
    assert len(focal) == len(triplets) == 34 and len({r['genome'] for r in focal}) == 33
    focal_test = [r['id'] for r in focal if r['split'] == 'test']
    assert focal_test == [263, 266, 275, 276, 283, 284, 288]
    assert (len(train), len(test), sum(labels)) == (321, 81, 39)
    return {'original_cells': dict(zip([f'{c}1221' for c in 'ABCDEF'], source)),
            'nfembed_literature_csv_record': matches[0], 'aggregation': aggregation,
            'same_citation_controls': controls, 'focal': focal, 'focal_test_ids': focal_test,
            'max_carmna_log_target_abs_error': max(errors),
            'sensitivity': bounds(sum(labels), len(labels)-sum(labels), len(focal_test))}


if __name__ == '__main__':
    result = recompute()
    # Normalize tuples to JSON arrays before comparing.
    payload = json.dumps(result, indent=2, ensure_ascii=False) + '\n'
    path = ROOT / 'results.json'
    if sys.argv[1:] == ['--write']:
        path.write_text(payload, encoding='utf-8')
    else:
        assert not sys.argv[1:]
        assert json.loads(payload) == json.loads(path.read_text(encoding='utf-8'))
        print('Verified workbook aggregation, both splits and target joins, and Table 6 bounds.')
