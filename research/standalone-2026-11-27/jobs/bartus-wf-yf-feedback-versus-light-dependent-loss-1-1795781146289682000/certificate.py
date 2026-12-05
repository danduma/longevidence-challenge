"""Necessary phase-velocity inequalities for the feedback model.

A fast crossing uses Jensen's inequality on the concave transformed velocity.
A slow crossing requires one endpoint velocity at most the mean crossing speed.
Enumerate the disjunctions by splitting only when the relaxed LP violates both.
"""
import numpy as np
from scipy.optimize import linprog


def test_feedback_box(data, mid, scale=1, initial='observed', padding=1e-8):
    fast, slow = [], []
    for d, j in zip(data, (1, mid/5.1, .5)):
        lo = np.maximum(0, d[:,1]-scale*d[:,2])
        hi = d[:,1]+scale*d[:,2]
        if initial == 'zero':
            lo[0] = hi[0] = 0
        # A fixed positive observed initial condition is relaxed to its SD box.
        z = lambda x: x/(1-x/10)
        def coeff(Z):
            x = Z/(1+Z/10)
            return np.array([j,j*j,j*x,j*j*x,-j**.5*(Z+Z*Z/10)])
        rising = any(lo[i] > hi[0] for i in range(1, len(d)))
        if not rising:
            continue
        for i, (t0, *_) in enumerate(d):
            for k in range(i+1, len(d)):
                dt = d[k,0]-t0
                if lo[k] > hi[i]:
                    a, b = z(hi[i]), z(lo[k])
                    fast.append((-coeff((a+b)/2), -(b-a)/dt))
                if hi[k] > lo[i] > hi[0]:
                    a, b = z(lo[i]), z(hi[k])
                    slow.append((coeff(a),coeff(b),(b-a)/dt))
                if i == 0 and hi[k] > lo[0]:
                    a, b = z(lo[0]), z(hi[k])
                    slow.append((coeff(a),coeff(b),(b-a)/dt))
    calls = 0
    def feasible(rows):
        nonlocal calls
        calls += 1
        mat, rhs = zip(*rows)
        mat, rhs = np.asarray(mat), np.asarray(rhs) + padding
        opt = linprog(np.zeros(5), A_ub=mat, b_ub=rhs, bounds=(0, None),
                      method='highs', options={'primal_feasibility_tolerance': 1e-9})
        if opt.status == 2:
            # A nonnegative combination of the rows has a nonnegative LHS
            # for all physical coefficients, but a strictly negative RHS.
            dual = linprog(rhs, A_ub=-mat.T, b_ub=-np.full(5, 1e-9),
                           A_eq=np.ones((1, len(rhs))), b_eq=[1],
                           bounds=(0, None), method='highs',
                           options={'primal_feasibility_tolerance': 1e-10})
            if not dual.success or min(dual.x) < 0 or min(dual.x @ mat) <= 0 or dual.fun >= -1e-8:
                raise RuntimeError('Could not validate a strict infeasibility witness')
            return False
        if not opt.success:
            raise RuntimeError(opt.message)
        violation = [min(a@opt.x, b@opt.x)-c for a,b,c in slow]
        index = int(np.argmax(violation))
        if violation[index] <= padding + 1e-8:
            return True
        a, b, c = slow[index]
        return feasible(rows+[(a,c)]) or feasible(rows+[(b,c)])
    return feasible(fast), calls


if __name__ == '__main__':
    from analysis import DATA
    for m in [3.8,3.3]:
        for initial in ['zero', 'observed']:
            for s in [1,1.1,1.2,1.5,2]:
                print(m, initial, s, test_feedback_box(DATA[:2],m,s,initial))
