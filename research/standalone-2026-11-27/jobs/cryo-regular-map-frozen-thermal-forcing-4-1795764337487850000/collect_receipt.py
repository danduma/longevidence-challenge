"""Collect endpoint and early-window metrics from the matched-reference runs."""
import json
from pathlib import Path

from analysis import gaps

ROOT = Path(__file__).resolve().parent


def main():
    results = {}
    for level in (0, 1):
        for order in (3, 4):
            stem = f'fixed-{level}-{order}'
            matched = json.loads((ROOT / f'matched-{stem}.json').read_text())
            original = json.loads((ROOT / 'archive' / f'{stem}.json').read_text())
            matched_gaps, original_gaps = gaps(matched), gaps(original)
            results[stem] = {
                'reference_shift_k': matched['reference_shift_k'],
                **{key: {'original_kpa': original_gaps[key]['paired'],
                         'matched_kpa': value['paired'],
                         'matched_tuned_lead_kpa': value['tuned_lead']}
                   for key, value in matched_gaps.items()},
            }
    results['baseline'] = {
        path.stem: {key: value['paired'] for key, value in gaps(
            json.loads(path.read_text())).items()}
        for path in sorted((ROOT / 'archive').glob('baseline-*.json'))
    }
    (ROOT / 'results.json').write_text(json.dumps(results, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
