"""Recompute pair counts, concordance and intervals with independent scoring code."""
import csv
import hashlib
import json
import math
import random
from collections import defaultdict
from pathlib import Path

# Reuse sequence parsing and alignment. Build all scoring inputs separately.
from analysis import load

ROOT = Path(__file__).resolve().parent


def rows(name):
    with (ROOT / 'sources' / name).open(newline='') as handle:
        return list(csv.DictReader(handle))


def finite(value):
    try:
        v = float(value)
        return v if math.isfinite(v) else None
    except ValueError:
        return None


def validate(mode, report, coverage, mapping_record, wide, source, quality):
    donor, recipient, coords, _, _, metadata = load(mode)
    assert json.loads(json.dumps(metadata)) == mapping_record
    donor_table = {r['mutant']: finite(r['VmaxRatio_logfit']) for r in source}
    by_site = defaultdict(list)
    by_start = defaultdict(list)
    for pos, residue in enumerate(donor, 1):
        by_start[residue].append(pos)
    for r in rows('target.csv'):
        mut = r['mutant']
        if mut == 'WT':
            continue
        j = int(mut[1:-1])
        if str(j) in mapping_record['excluded_sites']:
            continue
        i = coords[j-14]
        d = donor[i-1]
        key = f'{d}{i}{mut[-1]}'
        if mut[-1] == d or donor_table.get(key) is None or finite(r['DMS_score']) is None:
            continue
        by_site[j].append((mut[-1], float(r['DMS_score']), donor_table[key], wide[mut], quality.get(key)))
    by_site = {j: by_site[j] for j in sorted(by_site) if len(by_site[j]) > 1}
    assert len(by_site) == coverage['sites']
    assert sum(map(len, by_site.values())) == coverage['variants']
    assert sum(v[3] is not None for a in by_site.values() for v in a) == coverage['finite_ev']
    ref_shared = {j for j in by_site if donor[coords[j-14]-1] == recipient[j-1]}
    assert len(ref_shared) == coverage['shared_sites']
    if mode == 'blosum':
        assert {str(j):coords[j-14] for j in by_site} == report['site_map']
        for stratum, js in [('shared', ref_shared), ('differing', by_site.keys()-ref_shared)]:
            assert report['strata'][stratum] == dict(
                sites=len(js), variants=sum(len(by_site[j]) for j in js),
                shared_sites=len(js) if stratum == 'shared' else 0,
                finite_ev=sum(v[3] is not None for j in js for v in by_site[j]))

    records = {}
    for j, values in by_site.items():
        i = coords[j-14]
        d,t = donor[i-1], recipient[j-1]
        # Iterate from higher to lower measured target fitness. Count wins as two
        # integer units and ties as one, then normalize at each site.
        ordered = sorted(values, key=lambda row: row[1], reverse=True)
        records[j] = []
        for k, (a, af, ad, ae, aq) in enumerate(ordered):
            for b, bf, bd, be, bq in ordered[k+1:]:
                contrasts = {}
                for start in {t,d}:
                    pairs = [(donor_table.get(f'{start}{p}{a}'), donor_table.get(f'{start}{p}{b}'))
                             for p in by_start[start] if p != i]
                    diffs = [u-v for u,v in pairs if u is not None and v is not None]
                    assert diffs
                    contrasts[start] = (math.fsum(diffs),
                                        sum(1 if u > 0 else -1 if u < 0 else 0 for u in diffs))
                signals = dict(donor=ad-bd, ev=None if ae is None or be is None else ae-be,
                               recipient_start=contrasts[t][0], donor_start=contrasts[d][0],
                               recipient_start_vote=contrasts[t][1])
                precise = all(q and q[0] is not None and q[0]<1 for q in (aq,bq))
                strict = precise and all(q[1] is not None and q[1]<=.2 for q in (aq,bq))
                records[j].append((af==bf, signals, precise, strict))

    if mode == 'stable':
        check(records, report['conservative'], True, 0)
        return
    for stratum in ('all','shared','differing'):
        subset = {j: pairs for j,pairs in records.items() if stratum=='all' or
                  (j in ref_shared)==(stratum=='shared')}
        for qi, qual in enumerate(('all','precise','strict')):
            check(subset, report['primary'][stratum][qual], True, qi)
        check(subset, report['without_ev'][stratum], False, 0)


def check(records, published, require_ev, quality_level):
    keys = list(published['concordance'])
    site_scores = []
    all_ties = dict.fromkeys(published['ties'],0)
    total = missing = 0
    for cases in records.values():
        sums = dict.fromkeys(keys,0)
        n = 0
        for target_tie, scores, precise, strict in cases:
            if not (True, precise, strict)[quality_level]:
                continue
            if scores['ev'] is None:
                missing += 1
                if require_ev:
                    continue
            n += 1
            all_ties['truth'] += target_tie
            for key in keys:
                value = scores[key]
                all_ties[key] += value == 0
                sums[key] += 1 if value == 0 or target_tie else 2 if value > 0 else 0
        if n:
            site_scores.append([sums[key]/(2*n) for key in keys])
            total += n
    n = len(site_scores)
    assert (n,total,missing,all_ties) == (published['sites'],published['pairs'],
                                         published['missing_ev_pairs'],published['ties'])
    vectors = [v + [v[0]-x for x in v[1:]] for v in site_scores]
    samples = [[] for _ in vectors[0]]
    rng = random.Random(8721)
    for _ in range(10000):
        totals = [0.]*len(samples)
        for idx in (int(rng.random()*n) for _ in range(n)):
            for k, value in enumerate(vectors[idx]):
                totals[k] += value
        for values, sum_ in zip(samples,totals):
            values.append(sum_/n)
    expected = list(published['concordance'].values()) + list(published['donor_minus'].values())
    for measured, draws, (point, bounds) in zip(zip(*vectors),samples,expected):
        draws.sort()
        assert math.isclose(math.fsum(measured)/n, point, abs_tol=1e-12)
        assert all(math.isclose(a,b,abs_tol=1e-12) for a,b in zip(bounds,(draws[249],draws[9749])))


def main():
    for name, digest in json.loads((ROOT/'input-hashes.json').read_text()).items():
        assert hashlib.sha256((ROOT/'sources'/name).read_bytes()).hexdigest() == digest, name
    report = json.loads((ROOT/'results.json').read_text())
    wide = {r['sgRNA_target']:finite(r['EVcoup_predict']) for r in rows('fitness.csv') if r['number_muts']=='1'}
    source = rows('donor.csv')
    quality = {r['mutant']:(finite(r['Vmax_qbcov']),finite(r['NaN_fraction']))
               for r in rows('donor-bootstrap.csv')}
    validate('blosum',report,report['coverage'],report['mapping'],wide,source,quality)
    validate('stable',report,report['conservative_coverage'],report['conservative_mapping'],wide,source,quality)
    contrasts = report['primary']['all']['all']['donor_minus']
    assert contrasts['ev'][1][0] > 0
    for method in ('donor_start','recipient_start','recipient_start_vote'):
        assert contrasts[method][1][0] < 0 < contrasts[method][1][1]
    print('Verified matches, ties, site-weighted concordance and paired site-bootstrap intervals.')


if __name__ == '__main__':
    main()
