"""Equal-site pairwise rank benchmark. Python standard library only."""
import csv
import itertools
import json
import math
import random
import re
import statistics as stats
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
SRC = ROOT / 'sources'
AA = 'ACDEFGHIKLMNPQRSTVWY'
CODONS = dict(zip(map(''.join, itertools.product('TCAG', repeat=3)),
                  'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
ANCHORS = dict([(127,118),(140,131),(162,153),(230,221),(247,238),
                (251,242),(323,312),(392,381),(422,411),(432,421)])


def read(name):
    with (SRC / name).open(newline='') as handle:
        return list(csv.DictReader(handle))


def translate(dna):
    assert len(dna) % 3 == 0
    protein = ''.join(CODONS[dna[i:i+3]] for i in range(0, len(dna), 3))
    assert '*' not in protein.rstrip('*')
    return protein.rstrip('*')


def fasta(name):
    return translate(''.join((SRC / name).read_text().splitlines()[1:]).upper())


def sequences():
    donor = ''.join((SRC / 'donor.fa').read_text().splitlines()[1:])
    trimmed = fasta('donor.fna')
    assert donor[2:2+len(trimmed)] == trimmed
    with ZipFile(SRC / 'donor-supp.zip') as supplement:
        donor_gb = supplement.read('Plasmids and primers/np_11_64_1.gb').decode()
    donor_dna = ''.join(re.findall(r'[ACGTN]+', donor_gb.split('ORIGIN')[1].upper()))
    assert translate(donor_dna[1774:3172]) == donor
    assert re.search(r'/label="Rubisco"\s+/translation="([A-Z]+)"', donor_gb)[1] == donor
    native = fasta('native.fasta')
    target = None
    for row in read('target.csv'):
        m = row['mutant']
        if m == 'WT':
            reconstructed = row['mutated_sequence']
        else:
            i = int(m[1:-1]) - 1
            variant = row['mutated_sequence']
            assert variant[i] == m[-1]
            reconstructed = variant[:i] + m[0] + variant[i+1:]
        if target is None:
            target = reconstructed
        assert target == reconstructed
    gb = (SRC / 'target.gb').read_text()
    plasmid = ''.join(re.findall(r'[acgtnew]+', gb.split('ORIGIN')[1])).upper()
    parent = translate(plasmid[2792:4247])
    assert parent == ''.join(re.search(r'/label=full\s+/translation="([^"]+)', gb)[1].split())
    assert parent[:15] == target[:15] == 'MWSHPQFEKGSGSGS'
    changes = lambda a,b: [f'{x}{i}{y}' for i,(x,y) in enumerate(zip(a,b),1) if x != y]
    assert len(native) + 14 == len(target) == len(parent)
    ref = ''.join((SRC / 'pacbio-reference.fa').read_text().splitlines()[1:]).upper()
    start = ref.index('ATGTGGAGTCATCCTCAGTTCGAGAAG')
    assert translate(ref[start:start+3*len(target)]) == target
    return donor, native, target, changes(native, 'M'+target[15:]), changes(native,'M'+parent[15:])


def author_alignment(donor, target):
    records = (SRC / 'ev.a2m').read_text().split('>')
    query = ''.join(records[1].splitlines()[1:])
    homolog = ''.join(next(r for r in records if r.startswith('UniRef90_P04718/1-457')).splitlines()[1:])
    ungap = lambda s: ''.join(c for c in s if c.isalpha()).upper()
    assert ungap(query) == target
    assert len(ungap(homolog)) == 457
    assert [i for i,(x,y) in enumerate(zip(donor,ungap(homolog)),1) if x!=y] == [91]
    def positions(sequence):
        i = 0
        for c in sequence:
            i += c.isalpha()
            if c.isupper() or c == '-':
                yield i if c.isupper() else None
    q, h = list(positions(query)), list(positions(homolog))
    assert len(q) == len(h) == 375
    return {j:i for j,i in zip(q,h) if j is not None and i is not None}



def align(a,b,match,mismatch,opening,extension, matrix=None):
    """Global affine alignment with three terminal states."""
    n,m = len(a),len(b)
    neg = -10**8
    score = [[(neg,neg,neg) for _ in range(m+1)] for _ in range(n+1)]
    trace = [[None]*(m+1) for _ in range(n+1)]
    score[0][0] = (0,neg,neg)
    for i in range(1,n+1):
        score[i][0] = (neg,opening+(i-1)*extension,neg)
        trace[i][0] = (None,1 if i>1 else 0,None)
    for j in range(1,m+1):
        score[0][j] = (neg,neg,opening+(j-1)*extension)
        trace[0][j] = (None,None,2 if j>1 else 0)
    for i,x in enumerate(a,1):
        for j,y in enumerate(b,1):
            d = score[i-1][j-1]
            u = score[i-1][j]
            l = score[i][j-1]
            diag = max(range(3), key=d.__getitem__)
            up = 0 if u[0]+opening >= u[1]+extension else 1
            left = 0 if l[0]+opening >= l[2]+extension else 2
            score[i][j] = (d[diag]+(matrix[x,y] if matrix else match if x==y else mismatch),
                           u[up]+(extension if up else opening),
                           l[left]+(extension if left else opening))
            trace[i][j] = (diag,up,left)
    i,j = n,m
    state = max(range(3), key=score[i][j].__getitem__)
    mapping = {}
    while i or j:
        previous = trace[i][j][state]
        if state == 0:
            mapping[j] = i
        i -= state != 2
        j -= state != 1
        state = previous
    return mapping


def num(value):
    try:
        return float(value)
    except ValueError:
        return math.nan


def load(mapping_mode="stable"):
    donor,native,target,base_changes,parent_changes = sequences()
    assert base_changes == ['S162P', 'G422R']
    assert parent_changes == ['F90A', 'S162P', 'G422R']
    mapping = align(donor,native,3,-2,-10,-1)
    lines = [line.split() for line in (SRC / "BLOSUM62").read_text().splitlines() if not line.startswith("#")]
    matrix = {(r[0], aa): int(v) for r in lines[1:] for aa,v in zip(lines[0],r[1:])}
    alternate = align(donor,native,0,0,-11,-1,matrix)
    reversed_map = {len(native)+1-j:len(donor)+1-i for j,i in
                    align(donor[::-1],native[::-1],3,-2,-10,-1).items()}
    for j,i in ANCHORS.items():
        assert mapping[j] == alternate[j] == reversed_map[j] == i, (j,i,mapping.get(j))
    msa = author_alignment(donor,target)
    donor_scores = defaultdict(dict)
    for row in read('donor.csv'):
        i = int(row['position'])
        x,y = row['WTresidue'],row['residue']
        assert donor[i-1] == x and row['mutant'] == f'{x}{i}{y}'
        assert y not in donor_scores[i]
        value = num(row['VmaxRatio_logfit'])
        if y in AA and y != x and math.isfinite(value):
            donor_scores[i][y] = value

    fitness = {row['sgRNA_target']: row for row in read('fitness.csv')
               if row['number_muts']=='1'}
    stable = mapping
    if mapping_mode == "blosum":
        mapping = alternate
    observed = defaultdict(dict)
    excluded_sites = {}
    gap_sensitive = {}
    map_support = {}
    missing = defaultdict(int)
    for row in read('target.csv'):
        mut = row['mutant']
        if not re.fullmatch(r'[A-Z]\d+[A-Z]',mut):
            assert mut == 'WT'
            continue
        j,y = int(mut[1:-1]),mut[-1]
        k = j-14
        assert target[j-1] == mut[0] and y in AA and y != mut[0]
        f = num(row['DMS_score'])
        wide = fitness[mut]
        assert math.isclose(f,num(wide['norm_CL_N2']),abs_tol=1e-12)
        i = mapping.get(k)
        if len({stable.get(k),alternate.get(k),reversed_map.get(k)}) > 1:
            gap_sensitive[j] = [stable.get(k),alternate.get(k),reversed_map.get(k),msa.get(j)]
        if i is not None:
            assert msa.get(j) in (None,i)
            if mapping_mode == 'blosum' and stable.get(k) != i:
                assert msa[j] == i and reversed_map[k] == i
        if i is None or (mapping_mode == "stable" and (alternate.get(k)!=i or reversed_map.get(k)!=i)):
            excluded_sites[j] = [stable.get(k),alternate.get(k),reversed_map.get(k)]
            missing["unmapped"] += 1
            continue
        map_support[j] = i
        if not math.isfinite(f):
            missing["recipient_nonfinite"] += 1
        elif y == donor[i-1]:
            missing["donor_reference"] += 1
        elif y not in donor_scores[i]:
            missing["donor_missing_or_nonfinite"] += 1
        else:
            missing["common_finite_nonreference"] += 1
        assert y not in observed[j]
        observed[j][y] = (f,num(wide['EVcoup_predict']))
    info = dict(base_changes=base_changes,parent_changes=parent_changes,
                sequence_lengths=[len(donor),len(native),len(target)],
                excluded_sites=excluded_sites, anchors=ANCHORS, gap_sensitive=gap_sensitive,
                recipient_rows=dict(missing), author_msa_matches=sum(msa.get(j)==i for j,i in map_support.items()))
    return donor,target,mapping,donor_scores,observed,info


def compare(x,y):
    return (x > y) - (x < y)


def all_pairs(mapping_mode):
    donor,target,mapping,scores,observed,info = load(mapping_mode)
    quality = {r['mutant']: (num(r['Vmax_qbcov']),num(r['NaN_fraction']))
               for r in read('donor-bootstrap.csv')}
    starts = defaultdict(list)
    for i, res in enumerate(donor,1):
        starts[res].append(i)
    sites = {}
    for j, panel in sorted(observed.items()):
        i = mapping[j-14]
        x,r = donor[i-1],target[j-1]
        common = sorted(y for y,(fitness,_) in panel.items()
                        if y in scores[i] and math.isfinite(fitness))
        if len(common) < 2:
            continue
        cases = []
        for a,b in itertools.combinations(common,2):
            truth = compare(panel[a][0],panel[b][0])
            ev_a,ev_b = panel[a][1],panel[b][1]
            # Fit a position-independent substitution contrast using only other donor sites.
            # Co-observing both alternatives cancels common site offsets.
            def contrast(indices, vote=False):
                differences = [scores[k][a]-scores[k][b] for k in indices
                               if k != i and a in scores[k] and b in scores[k]]
                if vote:
                    differences = [compare(v,0) for v in differences]
                return stats.mean(differences) if differences else math.nan
            q = [quality.get(f'{x}{i}{y}', (math.nan,math.nan)) for y in (a,b)]
            cases.append(dict(truth=truth, donor=compare(scores[i][a],scores[i][b]),
                              ev=compare(ev_a,ev_b) if all(map(math.isfinite,(ev_a,ev_b))) else None,
                              recipient_start=compare(contrast(starts[r]),0),
                              donor_start=compare(contrast(starts[x]),0),
                              recipient_start_vote=compare(contrast(starts[r],True),0),
                              precise=all(v < 1 for v,_ in q),
                              strict=all(v < 1 and w <= .2 for v,w in q)))
            assert math.isfinite(contrast(starts[r])) and math.isfinite(contrast(starts[x]))
        sites[j] = (x == r, len(common),sum(math.isfinite(panel[y][1]) for y in common),cases)
    return sites,info


METHODS = ('donor','ev','recipient_start','donor_start','recipient_start_vote')


def summarize(sites, stratum, quality, ev_required=True):
    rows = []
    ties = dict.fromkeys((*METHODS,'truth'),0)
    missing_pairs = 0
    for shared,_,_,cases in sites.values():
        if stratum != 'all' and shared != (stratum == 'shared'):
            continue
        eligible = [p for p in cases if quality == 'all' or p[quality]]
        missing_pairs += sum(p['ev'] is None for p in eligible)
        eligible = [p for p in eligible if p['ev'] is not None or not ev_required]
        if not eligible:
            continue
        methods = METHODS if ev_required else tuple(k for k in METHODS if k != 'ev')
        sums = []
        for key in methods:
            ties[key] += sum(p[key] == 0 for p in eligible)
            sums.append(stats.mean(.5+.5*p[key]*p['truth'] for p in eligible))
        ties['truth'] += sum(p['truth'] == 0 for p in eligible)
        rows.append((len(eligible),sums))
    n = len(rows)
    columns = list(zip(*(v for _,v in rows)))
    point = [stats.mean(v) for v in columns]
    differences = [tuple(a-b for a,b in zip(columns[0],v)) for v in columns[1:]]
    rng = random.Random(8721)
    boot = [[] for _ in range(2*len(columns)-1)]
    for _ in range(10000):
        sample = rng.choices(range(n),k=n)
        for results,values in zip(boot,columns+differences):
            results.append(sum(values[i] for i in sample)/n)
    def interval(v):
        v.sort()
        return [v[249],v[9749]]
    return dict(sites=n,pairs=sum(count for count,_ in rows),ties=ties,missing_ev_pairs=missing_pairs,
                concordance={k:[v,interval(b)] for k,v,b in zip(methods,point,boot)},
                donor_minus={k:[point[0]-v,interval(b)] for k,v,b in
                             zip(methods[1:],point[1:],boot[len(point):])})


def coverage(sites):
    return dict(sites=len(sites),variants=sum(v for _,v,_,_ in sites.values()),
                shared_sites=sum(shared for shared,*_ in sites.values()),
                finite_ev=sum(v for _,_,v,_ in sites.values()))


def run():
    primary,info = all_pairs('blosum')
    conservative,conservative_info = all_pairs('stable')
    _,_,load_map,_,_,_ = load('blosum')
    strata = ('all','shared','differing')
    return dict(mapping=info, coverage=coverage(primary), conservative_coverage=coverage(conservative),
                conservative_mapping=conservative_info,
                strata={s:coverage({j:v for j,v in primary.items() if v[0] == (s=='shared')})
                        for s in strata[1:]},
                primary={s:{q:summarize(primary,s,q) for q in ('all','precise','strict')}
                         for s in strata},
                conservative=summarize(conservative,'all','all'),
                without_ev={s:summarize(primary,s,'all',False) for s in strata},
                site_map={j:load_map[j-14] for j in primary})


if __name__ == '__main__':
    (ROOT/'results.json').write_text(json.dumps(run(),indent=2)+'\n')
