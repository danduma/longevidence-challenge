"""Paired initial-state replay on the released Vitrify phantom."""
import argparse
import json
import math
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from baseline import ROOT, Mechanics, design_fields, material, rat_heart_cryobag, thermal


def cool(phantom, dt_max, tolerance):
    labels = phantom.labels
    active = labels >= 0
    wall = labels[active] == 0
    index = np.full(labels.shape, -1)
    index[active] = np.arange(active.sum())
    edges = np.pad(index, 1, constant_values=-1)
    pairs = []
    surface = np.zeros(active.sum())
    for axis in range(3):
        a = np.take(edges, range(edges.shape[axis]-1), axis)
        b = np.take(edges, range(1, edges.shape[axis]), axis)
        both = (a >= 0) & (b >= 0)
        pairs.append((a[both], b[both]))
        surface += np.bincount(a[(a >= 0) & (b < 0)], minlength=len(surface))
        surface += np.bincount(b[(b >= 0) & (a < 0)], minlength=len(surface))
    i, j = (np.concatenate(x) for x in zip(*pairs))
    dx = phantom.spacing_m
    t = np.full(active.sum(), -20.)
    time = 0.
    times, history, chamber, segments = [], [], [], []
    for start, end in [(-20, -122), (-122, -122), (-122, -150), (-150, -150)]:
        ramp = start != end
        length = (start-end)*1.5
        elapsed = 0.
        incomplete = True
        while incomplete:
            dt = min(dt_max, length-elapsed) if ramp else dt_max
            ambient = start - (elapsed + dt/2)/1.5 if ramp else end
            cap, k = material(t, wall)
            flux = (2*k[i]*k[j]/(k[i]+k[j]))*(t[j]-t[i])/dx**2
            # Robin resistance at the outer face plus cell-centre half-cell conduction.
            loss = surface*(ambient-t)/(dx*(1/80 + dx/(2*k)))
            t = t + dt*(loss + np.bincount(i, flux, minlength=len(t)) -
                        np.bincount(j, flux, minlength=len(t)))/cap
            elapsed += dt
            time += dt
            times.append(time)
            history.append(t)
            chamber.append(start-elapsed/1.5 if ramp else end)
            assert elapsed < 3600
            incomplete = (elapsed < length - 1e-10 if ramp
                          else np.max(np.abs(t-end)) > tolerance)
        segments.append(dict(duration_s=elapsed, max_offset_c=float(np.max(np.abs(t-end)))))
    return np.array(times), np.array(history), np.array(chamber), segments


def peaks(times, field, principal):
    flat = principal[:, :, -1]
    it, cell = np.unravel_index(flat.argmax(), flat.shape)
    return dict(mpa=float(flat[it, cell]/1e6), time_s=float(times[it]),
                specimen_cell=int(cell), coldest_active_c=float(field[it].min()))


def evaluate(spec):
    spacing, stride, tolerance, thermal_factor, cooling_step = spec
    phantom = rat_heart_cryobag(spacing)
    solver = Mechanics(phantom)
    with np.load(ROOT / 'sources/upstream/results/render_fields.npz') as released:
        parameters = released['optimized_parameters']
    loading = design_fields(phantom, parameters)
    temperatures = {}
    for name, duty in [('staged', parameters[3:]), ('full', np.ones(3))]:
        temperatures[name] = thermal(phantom, loading, duty, thermal_factor)
    dt = temperatures['staged'][0]
    if spacing == 1.4:
        with np.load(ROOT / 'sources/upstream/results/render_fields.npz') as released:
            np.testing.assert_array_equal(phantom.labels, released['labels'])
            np.testing.assert_allclose(loading, released['optimized_loading'], atol=1e-12)
    ct, path, ambient, segments = cool(phantom, dt, tolerance)
    # Force inclusion of segment changes and the final projection to uniform storage.
    edges = np.cumsum([s['duration_s'] for s in segments])
    ends = [np.argmin(abs(ct-edge)) for edge in edges]
    sampled = []
    last = -1
    for edge in ends:
        # Resolve the cooldown by bounding temperature motion and time between solves.
        for index in range(last+1, edge+1):
            since = ct[index] - (ct[last] if last >= 0 else 0.)
            previous = path[last] if last >= 0 else -20.
            if (index == edge or since >= 8*cooling_step or
                    np.max(np.abs(path[index]-previous)) >= .5*cooling_step):
                sampled.append(index)
                last = index
    ct = np.r_[ct[sampled], ct[-1]+dt]
    path = np.vstack([path[sampled], np.full(path.shape[1], -150.)])
    ambient = np.r_[ambient[sampled], -150.]
    cold, state = solver.solve(ct, path, initial_c=-20., chamber=ambient)
    residual = cold[-1]
    heart = phantom.labels[phantom.active_mask] >= 2
    record = dict(spacing_mm=spacing, stride=stride, thermal_step_s=dt,
                  mechanics_nominal_step_s=dt*stride, storage_tolerance_c=tolerance,
                  cooling_step_factor=cooling_step, cooling_mechanics_steps=len(ct),
                  segments=segments, residual_max_tension_mpa=float(residual.max()/1e6),
                  residual_min_principal_mpa=float(residual.min()/1e6))
    for name, (_, _, history, _, _, _, events) in temperatures.items():
        event_time, event_field = events['heart']
        assert abs(event_field[heart].min()+35.) < 1e-10
        after = np.flatnonzero(history[:, heart].min(axis=1) >= -35)[0]
        assert (after-1)*dt < event_time <= after*dt
        idx = np.arange(stride, after, stride)
        times = np.r_[idx*dt, event_time]
        path = np.vstack([history[idx], event_field])
        record[name] = dict(endpoint_s=event_time)
        for mode, initial_state in [('reset', None), ('inherited', state)]:
            principal, _ = solver.solve(times, path, state=initial_state)
            initial = np.zeros_like(residual) if initial_state is None else residual
            record[name][mode] = peaks(np.r_[0., times],
                                       np.vstack([history[0], path]),
                                       np.concatenate([initial[None], principal]))
    for mode in ('reset', 'inherited'):
        record[mode+'_gap_mpa'] = record['full'][mode]['mpa']-record['staged'][mode]['mpa']
    record['gap_change_mpa'] = record['inherited_gap_mpa']-record['reset_gap_mpa']
    print(spacing, stride, dt, tolerance, record['reset_gap_mpa'],
          record['gap_change_mpa'], flush=True)
    return record


CASES = [(1.4, 5, .01, 1, 1), (1.4, 2, .01, 1, 1), (1.4, 1, .01, 1, 1),
         (1.2, 2, .01, 1, 1), (1.2, 1, .01, 1, 1), (1.4, 2, .001, .5, .5)]


def calculate(cases=CASES):
    with ProcessPoolExecutor(max_workers=3) as workers:
        return list(workers.map(evaluate, cases))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--pilot', action='store_true')
    args = parser.parse_args()
    output = calculate(CASES[:1] if args.pilot else CASES)
    (ROOT / ('pilot.json' if args.pilot else 'results.json')).write_text(
        json.dumps(output, indent=2) + '\n')
