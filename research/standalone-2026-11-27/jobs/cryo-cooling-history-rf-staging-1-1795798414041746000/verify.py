"""Freshly solve the cooldown and both pairs, then test receipt and baseline."""
import json

import numpy as np

from analysis import ROOT, Mechanics, calculate, rat_heart_cryobag


def compare(actual, expected):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            compare(actual[key], expected[key])
    elif isinstance(expected, list):
        assert len(actual) == len(expected)
        for item, reference in zip(actual, expected, strict=True):
            compare(item, reference)
    else:
        np.testing.assert_allclose(actual, expected, rtol=1e-8, atol=2e-9)


def controls():
    m = Mechanics(rat_heart_cryobag(1.4))
    count = m.active.sum()
    uniform = np.repeat([[-30.], [-122.], [-150.]], count, axis=1)
    s, state = m.solve(np.array([1., 2., 3.]), uniform,
                       initial_c=-20., chamber=uniform[:, 0])
    np.testing.assert_allclose(s, 0., atol=.02)
    continued_uniform, _ = m.solve(np.array([1.]), uniform[-1:], state=state)
    np.testing.assert_allclose(continued_uniform, 0., atol=.02)

    # A nonuniform sub-glass pulse followed by uniform cooling should retain
    # stress. A split run must carry both state arrays, with the local clock reset.
    perturbation = np.linspace(0., 40., count)
    path = np.vstack([-150.+perturbation, uniform[-1], -150.+perturbation/2])
    all_s, _ = m.solve(np.array([1000., 1001., 1002.]), path)
    _, initial = m.solve(np.array([1000., 1001.]), path[:2])
    replay_s, _ = m.solve(np.array([1.]), path[2:], state=initial)
    np.testing.assert_allclose(all_s[-1], replay_s[0], rtol=0., atol=1e-7)
    assert np.max(np.abs(all_s[1])) > 1000.


def resolution(rows):
    a, b, c, d, e, f = rows
    shift = 'gap_change_mpa'
    changes = [row[shift] for row in rows]
    time = max(abs(b[shift]-c[shift]), abs(d[shift]-e[shift]))
    # f and c have equal nominal warming mechanics cadence. f also halves
    # cooling sampling tolerances and thermal step, and tightens both holds.
    thermal_and_hold = abs(f[shift]-c[shift])
    space = abs(c[shift]-e[shift])
    return dict(observed_min_mpa=min(changes), observed_max_mpa=max(changes),
                mechanics_discrepancy_mpa=time, space_discrepancy_mpa=space,
                thermal_hold_discrepancy_mpa=thermal_and_hold,
                additive_discrepancy_mpa=time+space+thermal_and_hold)


def main():
    controls()
    rows = calculate()
    expected = json.loads((ROOT / 'results.json').read_text())
    reference = json.loads((ROOT / 'sources/accepted-baseline.json').read_text())
    compare(rows, expected)
    for row in rows:
        grid = f"grid_{row['spacing_mm']}_mm"
        factor_is_one = row['storage_tolerance_c'] == .01
        for schedule, old_name in [('staged', 'optimized'), ('full', 'unthrottled')]:
            old = reference[grid].get(old_name, {}).get('cadences', {}).get(str(row['stride']))
            if old is not None and factor_is_one:
                np.testing.assert_allclose(row[schedule]['reset']['mpa'],
                                           old['heart']['peak_mpa'], atol=2e-9, rtol=1e-8)
        for index in (1, 3):
            assert row['segments'][index]['max_offset_c'] <= row['storage_tolerance_c']
        assert row['residual_max_tension_mpa'] > .01
        assert row['residual_min_principal_mpa'] < -.01
        for mode in ('reset', 'inherited'):
            difference = row['full'][mode]['mpa']-row['staged'][mode]['mpa']
            np.testing.assert_allclose(row[mode+'_gap_mpa'], difference, atol=1e-12)
            assert difference > .09
    compare(resolution(rows), json.loads((ROOT / 'resolution.json').read_text()))
    print("Verified fresh cooldown and paired RF replay, uniform and restart controls, "
          "and accepted stress-free baseline. Paired resolution:", resolution(rows))


if __name__ == '__main__':
    main()
