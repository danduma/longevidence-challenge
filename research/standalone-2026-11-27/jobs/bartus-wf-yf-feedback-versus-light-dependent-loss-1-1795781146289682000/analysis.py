"""Fit Fig. S4 means in hours, micromolar, and I normalized to 5.10 mW/cm²."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares

ROOT = Path(__file__).resolve().parent
ROWS = list(csv.reader((ROOT / 'sources/prism-data.csv').open()))
DATA = [np.array([[float(row[k]) for k in [0, c, c+1, c+2, n]]
                  for row in ROWS if row[c]]) for c, n in [(1, 17), (5, 15), (9, 13)]]
PUBLISHED = np.array([.382e-3, 5.894, 3.349e3, 6.868e4, 9.951e-2])
IH = .0051
# Table uses mM, W/cm² and seconds. Incorporate the initial pool squared.
TABLE = PUBLISHED * np.array([IH*.02**2*3.6e6, IH**2*.02**2*3.6e6,
                             IH*.02**2*3600, IH**2*.02**2*3600, IH**.5*3600])


def trajectory(t, x0, a, g, loss, method='LSODA'):
    """Solve the scalar closed-pair model at the supplied time stamps."""
    a, g, loss = map(float, (a, g, loss))
    def rhs(_, x):
        return (a + g*x)*(1-x/10)**2-loss*x
    return solve_ivp(rhs, (0, t[-1]), [x0], t_eval=t, method=method,
                     atol=1e-10, rtol=2e-8).y[0]


def rates(p, model, lights, profile):
    a = p[0]*lights+p[1]*lights**2
    g = np.zeros(len(lights))
    if model == 'feedback':
        if profile is None:
            g = p[2]*lights+p[3]*lights**2
            loss = p[4]*lights**.5
        else:
            g = profile*(p[2]*lights+(1-p[2])*lights**2)
            loss = p[3]*lights**.5
    elif model == 'free exponent':
        loss = p[2]*lights**p[3]
    elif model == 'independent losses':
        loss = p[2:]
    else:
        loss = p[2]*lights**.5
    return list(zip(a, g, loss))


def fit(model, mid, released, initial, profile=None, warm=None, method='LSODA'):
    lights = np.array([1, mid/5.1, .5][:3 if released else 2])
    data = DATA[:len(lights)]
    x0 = [d[0, 1] if initial == 'observed' else 0 for d in data]

    def predict(p):
        return [trajectory(d[:, 0], x, *r, method=method)
                for d, x, r in zip(data, x0, rates(p, model, lights, profile))]

    def residual(p):
        return np.concatenate([(y-d[:, 1])/d[:, 2] for y, d in zip(predict(p), data)])

    a0 = [.02, .05]
    if model == 'feedback':
        starts = [TABLE, [*a0, .5, 1, 1], [*a0, 6, 4, 9]]
        upper = [np.inf]*5
        if profile is not None:
            starts = [[*a0, f, max(.1, profile*.93)] for f in [0, .5, 1]]
            upper = [np.inf, np.inf, 1, np.inf]
        lower = [0]*len(upper)
    elif model == 'free exponent':
        starts = [[*a0, .2, e] for e in [-6, 0, 6]]
        lower, upper = [0, 0, 0, -np.inf], [np.inf]*4
    elif model == 'independent losses':
        starts = [[*a0, *([l]*len(lights))] for l in [.2, 2]]
        lower, upper = [0]*len(starts[0]), [np.inf]*len(starts[0])
    else:
        starts = [[*a0, .2], [.3, .01, 2]]
        lower, upper = [0]*3, [np.inf]*3
    if warm is not None:
        starts = [warm, *starts]
    best = None
    for start in starts:
        sol = least_squares(residual, start, bounds=(lower, upper), x_scale='jac',
                            diff_step=2e-4, ftol=1e-8, max_nfev=180)
        if best is None or sol.cost < best.cost:
            best = sol
    return dict(parameters=best.x.tolist(), n_estimated=len(best.x),
                objective=2*best.cost, max_abs_sd=max(abs(best.fun)),
                by_series=[float(z@z) for z in np.split(best.fun, len(data))],
                prediction=[y.tolist() for y in predict(best.x)],
                rates=rates(best.x, model, lights, profile),
                converged=bool(best.success))


def bound(mid, multiple=1):
    high, middle, _ = DATA
    i1, i5 = [np.flatnonzero(middle[:,0] == t)[0] for t in [1, 5]]
    u = middle[i1,1]+multiple*middle[i1,2]
    v = middle[i5,1]-multiple*middle[i5,2]
    x0_min = max(0, middle[0,1]-multiple*middle[0,2])
    xh_max = high[0,1]+multiple*high[0,2]
    loss = brentq(lambda l: sum(np.exp(-l*np.arange(1,5)))-(v-u)/(u-x0_min), 0, 10)
    source = (u-x0_min*np.exp(-loss))*loss/(-np.expm1(-loss))/(1-u/10)**2
    return dict(middle_loss_upper_h=loss, middle_source_upper_uM_h=source,
                high_one_hour_upper_uM=xh_max+(5.1/mid)**2*source,
                high_one_hour_lower_uM=high[i1,1]-multiple*high[i1,2])


def main():
    from certificate import test_feedback_box

    results = {'feedback_tolerance_certificates': {
        f'{mid}/{initial}/{n_sd}': test_feedback_box(DATA[:2], mid, n_sd, initial)
        for mid in (3.8, 3.3) for initial in ('zero','observed') for n_sd in (1,1.5)},
        'bounds': {str(mid): bound(mid) for mid in (3.8, 3.3)},
               'table_rates': TABLE.tolist(), 'fits': {},
               'display': {str(c): [float(sum(((d[:,c]-d[:,1])/d[:,2])**2))
                                    for d in DATA] for c in [3,4]}}
    results['table_replay'] = {
        i: [trajectory(d[:,0], d[0,1] if i == 'observed' else 0, *r).tolist()
            for d,r in zip(DATA,rates(TABLE,'feedback',np.array([1,3.8/5.1,.5]),None))]
        for i in ['zero','observed']}
    for mid in (3.8, 3.3):
        for released in (False, True):
            for initial in ('zero', 'observed'):
                key = f'{mid}/{released}/{initial}'
                fits = {}
                for model in ('feedback', 'published null', 'free exponent', 'independent losses'):
                    fits[model] = fit(model, mid, released, initial)
                    print(key, model, round(fits[model]['objective'],4),
                          round(fits[model]['max_abs_sd'],4), flush=True)
                best = sum(fits['feedback']['parameters'][2:4])
                fits['profile'] = {'0': fits['published null']}
                fits['profile'].update({str(g): fit('feedback',mid,released,initial,g)
                                        for g in sorted({1,2,4,8,16,32,64,best})})
                results['fits'][key] = fits
    (ROOT / 'results.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
