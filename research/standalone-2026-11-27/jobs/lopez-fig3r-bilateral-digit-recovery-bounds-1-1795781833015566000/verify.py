"""Independently tile the observed margins with whole-animal patterns."""
import hashlib
import json
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# Each pattern consumes observed positive/zero limbs and singleton slots,
# then adds either one bilateral success or zero.
PATTERNS = ((2, 0, 0, 1), (1, 1, 0, 0), (0, 2, 0, 0),
            (1, 0, 1, 0), (1, 0, 1, 1), (0, 1, 1, 0))


@lru_cache(None)
def possible(p, z, s):
    if min(p, z, s) < 0:
        return frozenset()
    if (p, z, s) == (0, 0, 0):
        return frozenset({0})
    return frozenset(add + subtotal for dp, dz, ds, add in PATTERNS
                     for subtotal in possible(p - dp, z - dz, s - ds))


@lru_cache(None)
def detailed(p, z, s):
    if (p, z, s) == (0, 0, 0):
        return {(0, 0, 0)}
    return {(success + add, single_positive + dp * ds, latent + add * ds)
            for dp, dz, ds, add in PATTERNS if dp <= p and dz <= z and ds <= s
            for success, single_positive, latent in detailed(p - dp, z - dz, s - ds)}


def fisher(first, second):
    columns = [a + b for a, b in zip(first, second)]
    size = sum(first)

    def weight(row):
        result = 1
        for n, x in zip(columns, row):
            result *= comb(n, x)
        return result

    observed = weight(first)
    return Fraction(sum(weight(row) for row in product(*(range(c + 1) for c in columns))
                        if sum(row) == size and weight(row) <= observed),
                    comb(sum(columns), size))


def check():
    for path, expected in json.loads((ROOT / "source-hashes.json").read_text()).items():
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == expected, path
    counts = json.loads((ROOT / "counts.json").read_text())
    data = json.loads((ROOT / "results.json").read_text())
    assert data["counts"] == counts
    treated, control = counts["hps_hormone"], counts["hps_vehicle"]
    margins = [(sum(row[1:]), row[0]) for row in (treated, control)]
    scenario_map = {tuple(r["singletons"]): r for r in data["scenarios"]}
    allowed = set(product(*(range(0, sum(margin) + 1, 2) for margin in margins)))
    assert set(scenario_map) == allowed and len(data["scenarios"]) == len(allowed)
    lower_by_budget = {}
    for (s, t), record in scenario_map.items():
        slots = (s, t)
        sizes = [(sum(margin) + k) // 2 for margin, k in zip(margins, slots)]
        support = [sorted(possible(*margin, k)) for margin, k in zip(margins, slots)]
        assert sizes == record["animals"] and support == record["attainable_success_counts"]
        differences = {Fraction(a, sizes[0]) - Fraction(b, sizes[1])
                       for a, b in product(*support)}
        endpoints = [min(differences), max(differences)]
        assert endpoints == list(map(Fraction, record["risk_difference"]))
        for endpoint, witnesses in zip(endpoints, record["endpoint_witnesses"]):
            rates = []
            for w, (p, z), k, n in zip(witnesses, margins, slots, sizes):
                pp, mixed, zz, sp, sz, latent = w
                assert min(w) >= 0 and latent <= sp
                assert (2 * pp + mixed + sp, 2 * zz + mixed + sz, sp + sz) == (p, z, k)
                assert pp + mixed + zz + sp + sz == n
                rates.append(Fraction(pp + latent, n))
            assert rates[0] - rates[1] == endpoint
        lower_by_budget.setdefault(s + t, []).append(endpoints[0])

    complete = scenario_map[(0, 0)]
    assert list(map(Fraction, complete["risk_difference"])) == [Fraction(4, 15), Fraction(7, 9)]
    assert min(lower_by_budget[2]) == Fraction(1, 10)
    assert min(k for k, values in lower_by_budget.items() if min(values) <= 0) == 4
    signatures = set()
    for (s, t), record in scenario_map.items():
        if s + t != 4:
            continue
        nt, nc = record["animals"]
        for (a, p, x), (b, q, y) in product(detailed(*margins[0], s),
                                             detailed(*margins[1], t)):
            difference = Fraction(a, nt) - Fraction(b, nc)
            if difference <= 0:
                signatures.add((s, t, p, x, q, y, str(difference)))
    assert sorted(signatures) == list(map(tuple, data["four_singleton_nonpositive_signatures"]))
    tests = {(a, b): fisher([a, complete["animals"][0] - a],
                            [b, complete["animals"][1] - b])
             for a, b in product(*complete["attainable_success_counts"])}
    assert len(data["exploratory_animal_fisher_complete"]) == len(tests)
    assert {(a, b): Fraction(p) for a, b, p in data["exploratory_animal_fisher_complete"]} == tests
    assert list(map(Fraction, data["exploratory_animal_fisher_range"])) == [
        min(tests.values()), max(tests.values())]
    assert Fraction(data["limb_exact_within_hps"]) == fisher(treated, control)
    print("Independently verified all 60 singleton scenarios, endpoint witnesses, "
          "four-singleton tipping threshold, six animal Fisher tests and within-HPS limb exact test.")


if __name__ == "__main__":
    check()
