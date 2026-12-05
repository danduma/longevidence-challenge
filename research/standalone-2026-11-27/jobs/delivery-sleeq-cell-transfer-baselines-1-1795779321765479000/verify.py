"""Independently recompute predictions and perturbation scores from worksheet cells."""
from itertools import product
import json
from math import fsum, isclose, log10, prod, sqrt
from pathlib import Path
from workbook import read_book

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / 'results.json').read_text())
SHEETS = {name: cells for name, cells, _ in read_book()}
ALL = tuple(range(8))
ROWS = (0, 1, 2)
NAMES = ['R9', 'TAT', 'ZF5.3', 'E5TAT', '5.3', 'pHD118', 'pHlip', 'HA2']


def read(sheet, gfp, rows, extras=False):
    x = SHEETS[sheet]
    cols = [chr(ord(gfp) + offset) for offset in range(1, 9)]
    assert [x[c + '2'] for c in cols] == NAMES
    result = []
    for start in (3, 17):
        ctrl_rows = rows + ((3, 4) if extras else ())
        assert all(c + str(start + 3) not in x for c in cols)
        baseline = fsum(x[gfp + str(start + i)] for i in ctrl_rows) / len(ctrl_rows)
        result.append([fsum(x[c + str(start + i)] for i in rows) / (len(rows) * baseline)
                       for c in cols])
    return result


def check(actual, expected):
    if not isclose(actual, expected, abs_tol=1e-12, rel_tol=1e-12):
        raise AssertionError(f'recomputed {actual:.16g} != recorded {expected:.16g}')


def metrics(source, target, recorded, keep=ALL, train=ALL, detail=None):
    sc, sa = source
    tc, ta = target
    raw = [c / a for c, a in zip(sc, sa)]
    pooled = prod(raw[j] for j in train) ** (1 / len(train))
    group = [[j for j in train if (j < 5) == (i < 5)] for i in ALL]
    class_factor = [prod(raw[j] for j in js) ** (1 / len(js)) for js in group]
    models = {'association': ta, 'direct': sc, 'pooled': [a * pooled for a in ta],
              'charge': [a * g for a, g in zip(ta, class_factor)],
              'identity': [a * r for a, r in zip(ta, raw)]}
    assert set(recorded) == set(models)
    for model, folds in models.items():
        residuals = [log10(folds[i] / tc[i]) for i in keep]
        check(fsum(abs(e) for e in residuals) / len(keep), recorded[model]['mae'])
        check(sqrt(fsum(e * e for e in residuals) / len(keep)), recorded[model]['rmse'])
        if detail:
            for name, truth, pred in zip(NAMES, tc, folds):
                check(log10(truth), detail['observed'][name])
                check(log10(pred), detail['predictions'][name][model])
    return models


fixed = [('Figure 4', 'C'), ('Supplementary Fig 7', 'C')]
adjusted = [('Figure 6', 'D'), ('Supplementary Fig 10', 'D')]
for index, direction in enumerate(('HEK293 to HeLa', 'HeLa to HEK293')):
    other = 1 - index
    for n in (3, 5):
        result = DATA['fixed'][direction][str(n)]
        src_extras, dst_extras = n == 5 and index == 1, n == 5 and other == 1

        def inputs(i=3, j=3):
            s = read(*fixed[index], tuple(r for r in ROWS if r != i), src_extras)
            t = read(*fixed[other], tuple(r for r in ROWS if r != j), dst_extras)
            return s, t

        source, target = inputs()
        metrics(source, target, result['scores'], detail=result)
        assert len(result['row_omissions']) == 15
        for i, j in product(range(4), repeat=2):
            if (i, j) != (3, 3):
                label = ' / '.join(str(r + 1) if r < 3 else '-' for r in (i, j))
                metrics(*inputs(i, j), result['row_omissions'][label])
        for i, name in enumerate(NAMES):
            keep = tuple(j for j in ALL if j != i)
            influence = result['construct_influence'][name]
            metrics(source, target, influence['scoring_without_identity'], keep=keep)
            refit = metrics(source, target, influence['scoring_and_pool_fits_without_identity'],
                            keep=keep, train=keep)
            check(log10(refit['charge'][i]),
                  influence['held_identity_charge_prediction_without_its_source_residual'])
        if index == 0:
            scores = result['scores']
            for metric in ('mae', 'rmse'):
                assert all(scores['charge'][metric] < scores[m][metric] for m in scores
                           if m != 'charge')
            assert all(s['charge']['mae'] < s['identity']['mae']
                       for s in result['row_omissions'].values())

    for label, s in [('both_adjusted', adjusted[index]),
                     ('fixed_source_adjusted_target', fixed[index])]:
        result = DATA['adjusted'][direction][label]
        metrics(read(*s, ROWS), read(*adjusted[other], ROWS), result['scores'], detail=result)

high = ('Supplementary Fig 11', 'C')
for label, s, t in [('HEK293 high to HeLa', high, fixed[1]),
                    ('HEK293 to HEK293 high', fixed[0], high)]:
    result = DATA['high_dose'][label]
    metrics(read(*s, ROWS), read(*t, ROWS), result['scores'], detail=result)

fig4, fig7 = (SHEETS[p[0]] for p in fixed)
assert fig4['D10'] == 1.12 and fig4['D3'] / fig4['C3'] == 10.16
assert fig4['D24'] == 2.18 and not isclose(fig4['D17'] / fig4['C17'], 2.18)
check(fsum(fig4['H' + str(r)] for r in (17, 18, 19)) / 3,
      DATA['audit']['HEK293']['A']['radiance_mean']['5.3'])
assert all(abs(fig7[f'{col}{17+i}'] / fig7['C17'] - fig7[f'{col}{24+i}']) < .005
           for col in 'DEFGHIJK' for i in range(3))
assert abs(fig7['D18'] / fig7['C18'] - fig7['D25']) > 1
for fixed_rows, adjusted_rows in [((4, 6, 7), (3, 4, 5)), ((18, 20, 21), (17, 18, 19))]:
    assert [fig7[f'C{i}'] for i in fixed_rows] == [
        SHEETS[adjusted[1][0]][f'D{i}'] for i in adjusted_rows]
print('Verified all model predictions and scores, row omissions, construct influence and selected source-audit checks.')
