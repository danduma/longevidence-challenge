"""Audit and score the released SLEEQ panels with experiment rows intact."""
from itertools import product
from math import log10, sqrt
from statistics import mean, stdev
import json
from pathlib import Path
from workbook import read_book

FUSIONS = ('R9', 'TAT', 'ZF5.3', 'E5TAT', '5.3', 'pHD118', 'pHlip', 'HA2')
NAMES = ('GFP', *FUSIONS)
PANELS = {'HEK293': 'Figure 4', 'HeLa': 'Supplementary Fig 7',
          'HEK293 adjusted': 'Figure 6', 'HeLa adjusted': 'Supplementary Fig 10',
          'HEK293 high': 'Supplementary Fig 11'}
ROOT = Path(__file__).resolve().parent

def read_panels():
    sheets = {name: values for name, values, _ in read_book()}
    panels = {}
    for panel, sheet in PANELS.items():
        values = sheets[sheet]
        has_free = values['C2'] == 'HiBiT peptide'
        columns = 'DEFGHIJKL' if has_free else 'CDEFGHIJK'
        headers = tuple(str(values[col + '2']) for col in columns)
        assert headers[0] in ('GFP', 'GFP-HiBiT') and headers[1:] == FUSIONS
        for header in (9, 16, 23, 30):
            assert tuple(str(values[col + str(header)]) for col in columns[1:]) == FUSIONS
        extra = 2 if panel == 'HeLa' else 0
        blocks = {}
        for key, start in [('C', 3), ('A', 17), ('fold_C', 10), ('fold_A', 24),
                           ('percent_C_over_A', 31)]:
            blocks[key] = {name: [values[col + str(start + i)]
                                  for i in range(3 + (extra if name == 'GFP' else 0))]
                           for name, col in zip(NAMES, columns)}
            if has_free:
                blocks[key]['free HiBiT'] = [values['C' + str(start + i)] for i in range(3)]
            if extra:
                assert all(col + str(start + i) not in values for col in columns[1:]
                           for i in (3, 4))
        panels[panel] = blocks
    return panels

def audit(panel):
    result = {}
    for k in ('C', 'A'):
        actual, printed = panel[k], panel['fold_' + k]
        row_ratios = {name: [x / y for x, y in zip(arr, actual['GFP'])]
                      for name, arr in actual.items()}
        result[k] = {'same_row_ratios': row_ratios,
                     'released_fold_mean': {n: mean(xs) for n, xs in printed.items()},
                     'released_fold_sem': {n: stdev(xs) / sqrt(len(xs)) for n, xs in printed.items()},
                     'ratio_of_means': {n: mean(xs) / mean(actual['GFP'][:len(xs)])
                                        for n, xs in actual.items()},
                     'radiance_mean': {n: mean(xs) for n, xs in actual.items()},
                     'radiance_sem': {n: stdev(xs) / sqrt(len(xs)) for n, xs in actual.items()},
                     'same_row_ratio_difference_over_0.015': {
                         n: [i + 1 for i, (a, b) in enumerate(zip(row_ratios[n], printed[n]))
                             if abs(a - b) > .015]
                         for n in actual}}
    ratios = {n: [100 * c / a for c, a in zip(xs, panel['A'][n])]
              for n, xs in panel['C'].items()}
    result['percent_C_over_A'] = {
        'reconstructed_values': ratios,
        'released_mean': {n: mean(xs) for n, xs in panel['percent_C_over_A'].items()},
        'released_sem': {n: stdev(xs) / sqrt(len(xs))
                         for n, xs in panel['percent_C_over_A'].items()}}
    return result

def relative(block, rows, extras=False):
    control = mean(block['GFP'][i] for i in (*rows, *((3, 4) if extras else ())))
    return {n: log10(mean(block[n][i] for i in rows) / control) for n in FUSIONS}

def predict(source_c, source_a, target_a, training=FUSIONS):
    residuals = {n: source_c[n] - source_a[n] for n in FUSIONS}
    classes = (FUSIONS[:5], FUSIONS[5:])
    charge = {n: mean(residuals[m] for m in group if m in training)
              for group in classes for n in group}
    pooled = mean(residuals[n] for n in training)
    return {n: {'association': target_a[n], 'direct': source_c[n],
                'pooled': target_a[n] + pooled, 'charge': target_a[n] + charge[n],
                'identity': target_a[n] + residuals[n]} for n in FUSIONS}

def score(predictions, observations, evaluation=FUSIONS):
    errors = {model: [predictions[n][model] - observations[n] for n in evaluation]
              for model in predictions[FUSIONS[0]]}
    return {model: {'mae': mean(map(abs, es)), 'rmse': sqrt(mean(e * e for e in es))}
            for model, es in errors.items()}

def compare(source, target, source_rows=(0, 1, 2), target_rows=(0, 1, 2),
            source_extras=False, target_extras=False, influence=False):
    source_c = relative(source['C'], source_rows, source_extras)
    source_a = relative(source['A'], source_rows, source_extras)
    target_a = relative(target['A'], target_rows, target_extras)
    predictions = predict(source_c, source_a, target_a)
    observed = relative(target['C'], target_rows, target_extras)
    result = {'predictions': predictions, 'observed': observed, 'scores': score(predictions, observed)}
    if influence:
        result['construct_influence'] = {}
        for omitted in FUSIONS:
            retained = tuple(n for n in FUSIONS if n != omitted)
            refit = predict(source_c, source_a, target_a, retained)
            result['construct_influence'][omitted] = {
                'scoring_without_identity': score(predictions, observed, retained),
                'scoring_and_pool_fits_without_identity': score(refit, observed, retained),
                'held_identity_charge_prediction_without_its_source_residual': refit[omitted]['charge']}
    return result

def run():
    panels = read_panels()
    out = {'audit': {n: audit(p) for n, p in panels.items()}, 'fixed': {}, 'adjusted': {}, 'high_dose': {}}
    assert all([panels['HeLa'][k]['GFP'][i] for i in (1, 3, 4)] == panels['HeLa adjusted'][k]['GFP']
               for k in ('C', 'A'))
    for s, t in [('HEK293', 'HeLa'), ('HeLa', 'HEK293')]:
        key = s + ' to ' + t
        out['fixed'][key] = {}
        for extras in (False, True):
            opts = {'source_extras': extras and s == 'HeLa', 'target_extras': extras and t == 'HeLa'}
            full = compare(panels[s], panels[t], **opts, influence=True)
            out['fixed'][key][str(5 if extras else 3)] = full
            full['row_omissions'] = {}
            # Cross every omission choice, including omitting in just one line.
            for i, j in product(range(4), repeat=2):
                if i == j == 3:
                    continue
                rs = tuple(k for k in range(3) if k != i)
                rt = tuple(k for k in range(3) if k != j)
                full['row_omissions'][f'{i+1 if i<3 else "-"} / {j+1 if j<3 else "-"}'] = (
                    compare(panels[s], panels[t], rs, rt, **opts)['scores'])
        out['adjusted'][key] = {
            'both_adjusted': compare(panels[s + ' adjusted'], panels[t + ' adjusted']),
            'fixed_source_adjusted_target': compare(panels[s], panels[t + ' adjusted'])}
    for s, t in [('HEK293 high', 'HeLa'), ('HEK293', 'HEK293 high')]:
        out['high_dose'][s + ' to ' + t] = compare(panels[s], panels[t])
    # Some control and fusion values recur exactly across dose panels.
    out['recurring_radiance_rows'] = {}
    for line in ('HEK293', 'HeLa'):
        fixed, adjusted = panels[line], panels[line + ' adjusted']
        out['recurring_radiance_rows'][line] = {
            n: [[i + 1, j + 1] for i, (c, a) in enumerate(zip(fixed['C'][n], fixed['A'][n]))
                for j, (d, b) in enumerate(zip(adjusted['C'][n], adjusted['A'][n]))
                if (c, a) == (d, b)]
            for n in NAMES}
    return out

if __name__ == '__main__':
    (ROOT / 'results.json').write_text(json.dumps(run(), indent=2) + '\n')
