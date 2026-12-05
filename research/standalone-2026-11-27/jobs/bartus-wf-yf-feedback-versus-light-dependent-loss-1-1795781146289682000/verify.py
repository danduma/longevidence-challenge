"""Re-extract the Prism observations and independently check the decisive claims."""
import csv
import io
import hashlib
import json
import math
from pathlib import Path
from zipfile import ZipFile
from xml.etree import ElementTree

import numpy as np
from scipy.integrate import solve_ivp

from certificate import test_feedback_box

root = Path(__file__).resolve().parent
sources = root / 'sources'
metadata = json.loads((sources / 'acs-si-meta.json').read_text())
assert hashlib.md5((sources / 'acs-si.pdf').read_bytes()).hexdigest() == metadata['files'][0]['computed_md5']
body = next(n for n in ElementTree.parse(sources / 'si-main.xml').getroot()
            if n.tag.endswith('}body'))
def equation(i):
    return ''.join(n.text or '' for n in body[i].iter() if n.tag.endswith('}t'))
assert '-vb(S16)' in equation(114)
assert 'MSSG=MSSG0-2MSSM(S17)' == equation(118)
assert any(n.tag.endswith('}rad') for n in body[83].iter())

with ZipFile(sources / 'si-ole1.ole') as archive:
    assert archive.testzip() is None
    csv_path = next(n for n in archive.namelist() if n.endswith('/data.csv'))
    raw = archive.read(csv_path)
    assert raw == (sources / 'prism-data.csv').read_bytes()
    sheet = json.loads(archive.read(next(n for n in archive.namelist()
                                         if n.startswith('data/sheets/') and n.endswith('sheet.json'))))
    labels = [json.loads(archive.read(f'data/sets/{uid}.json'))['title']
              for uid in sheet['table']['dataSets']]
    assert labels[:6] == ['exp_5.1','fitted_5.1','exp_3.3','fitted_3.8','exp_2.55','fitted_2.55']
    assert [x['string'] for x in labels[6:]] == ['wo_autocat_2.55','wo_autocat_3.8','wo_autocat_5.1']

rows = list(csv.reader(io.StringIO(raw.decode())))
series = [np.array([(float(row[0]),float(row[i]),float(row[i+1]))
                    for row in rows if row[i]]) for i in (1,5,9)]
for d in series:
    assert len(d) == 11 and np.all(d[:, 2] > 0)
    assert np.allclose(d[:,0], [0,.3333,.6667,1,2,3,4,5,7,9,11], atol=1e-10)
assert np.all(series[2][:,1] == .00348)

# Re-derive the exclusion with a relaxed middle initial floor of zero.
# v'(time)/v(time) <= -loss, and the 1-to-5 hour gain must follow
# the 0-to-1 hour gain. Use bisection, independently of analysis.py.
h, m, _ = series
results = json.loads((root/'results.json').read_text())
for mid in (3.8, 3.3):
    for width in (1, 1.5):
        u = m[3,1] + width*m[3,2]
        v = m[7,1] - width*m[7,2]
        low, high = 0., 1.
        for _ in range(60):
            k = (low+high)/2
            if sum(math.exp(-j*k) for j in range(1,5)) > (v-u)/u:
                low = k
            else:
                high = k
        cap = u*high/(-math.expm1(-high))/(1-u/10)**2
        limit = h[0,1]+width*h[0,2] + (5.1/mid)**2*cap
        assert limit < h[3,1]-width*h[3,2]
        if width == 1:
            assert limit < (.055 if mid == 3.8 else .068)
            tighter = results['bounds'][str(mid)]
            assert tighter['high_one_hour_upper_uM'] <= limit
            # Independently close the tighter bound with the released SD floor.
            floor = m[0,1]-m[0,2]
            k = tighter['middle_loss_upper_h']
            assert abs(sum(math.exp(-j*k) for j in range(1,5))-(v-u)/(u-floor)) < 1e-9
            a = (u-floor*math.exp(-k))*k/(-math.expm1(-k))/(1-u/10)**2
            assert abs(h[0,1]+h[0,2]+(5.1/mid)**2*a-tighter['high_one_hour_upper_uM']) < 1e-9
        for initial in ('zero','observed'):
            feasible, _ = test_feedback_box(series[:2], mid, width, initial, padding=1e-7)
            assert not feasible, (mid, width, initial)
            assert results['feedback_tolerance_certificates'][f'{mid}/{initial}/{width}'][0] is False

# Replay every fit with implicit Radau in the transformed concentration
# coordinate, with rate columns constructed directly from stored parameters.
assert len(results['fits']) == 8
for key, fits in results['fits'].items():
    mid, released, initial = key.split('/')
    j = np.array([1, float(mid)/5.1, .5][:3 if released == 'True' else 2])
    n = len(j)
    assert fits['profile']['0'] == fits['published null']
    for name, values, fixed_g in (
        [(k,v,None) for k,v in fits.items() if k != 'profile']
        + [('feedback',v,float(k)) for k,v in fits['profile'].items() if float(k) != 0]
    ):
        p = np.array(values['parameters'])
        assert values['n_estimated'] == len(p)
        assert np.all(p[:3] >= 0)
        a = j*p[0] + j*j*p[1]
        g = np.zeros(n)
        if name == 'feedback':
            assert np.all(p >= 0)
            if fixed_g is None:
                g = j*p[2] + j*j*p[3]
                loss = j**.5*p[4]
            else:
                assert p[2] <= 1
                g = fixed_g*(j*p[2]+j*j*(1-p[2]))
                loss = j**.5*p[3]
        elif name == 'published null':
            loss = j**.5*p[2]
        elif name == 'free exponent':
            loss = j**p[3]*p[2]
        else:
            loss = p[2:]
        assert np.all(loss >= 0) and len(loss) == n
        errors = []
        for i, d in enumerate(series[:n]):
            x0 = d[0,1] if initial == 'observed' else 0.
            def rhs(_, z):
                return a[i]+g[i]*z/(1+z/10)-loss[i]*z*(1+z/10)
            z = solve_ivp(rhs, (0,d[-1,0]), [x0/(1-x0/10)], t_eval=d[:,0],
                          method='Radau', rtol=1e-8, atol=1e-10).y[0]
            x = z/(1+z/10)
            assert np.allclose(x, values['prediction'][i], atol=1e-6, rtol=0)
            errors.extend((x-d[:,1])/d[:,2])
        assert abs(np.dot(errors,errors)-values['objective']) < .02
        assert abs(max(abs(x) for x in errors)-values['max_abs_sd']) < .001
    if n == 2:
        assert abs(fits['free exponent']['objective']-fits['independent losses']['objective']) < .01
        assert fits['feedback']['objective'] < fits['independent losses']['objective']
        assert fits['feedback']['max_abs_sd'] > 2.5
        assert fits['independent losses']['max_abs_sd'] > 3.5

# Choose the two primary competing models for fresh alternate-solver refits.
from analysis import fit
primary = results['fits']['3.8/False/observed']
for name in ('feedback', 'independent losses'):
    replay = fit(name, 3.8, False, 'observed', method='Radau')
    assert abs(replay['objective']-primary[name]['objective']) < .05

print('Prism extraction, loss-only bound, feedback infeasibility certificates, and fit replays passed.')
