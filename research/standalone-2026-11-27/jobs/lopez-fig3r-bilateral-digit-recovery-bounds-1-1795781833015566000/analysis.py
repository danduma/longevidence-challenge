"""Exact finite-cohort partial identification from Figure 3R."""
import json
from bisect import bisect_right
from itertools import accumulate
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def configurations(row, singles):
    """Yield witnesses (both+, mixed, both-, single+, single-, latent both+ singles)."""
    zero, positive = row[0], sum(row[1:])
    for single_positive in range(singles + 1):
        single_zero = singles - single_positive
        if single_positive > positive or single_zero > zero:
            continue
        p, z = positive - single_positive, zero - single_zero
        for mixed in range(p % 2, min(p, z) + 1, 2):
            for completed_positive in range(single_positive + 1):
                yield ((p - mixed) // 2, mixed, (z - mixed) // 2,
                       single_positive, single_zero, completed_positive)


def allocations(total, capacities):
    if not capacities:
        if total == 0:
            yield ()
        return
    for first in range(max(0, total - sum(capacities[1:])),
                       min(total, capacities[0]) + 1):
        for rest in allocations(total - first, capacities[1:]):
            yield (first, *rest)


def exact(rows):
    """Probability-ordered, fixed row/column margins, inclusive of ties."""
    rows = sorted(rows, key=sum)
    columns = tuple(map(sum, zip(*rows)))
    sizes = tuple(map(sum, rows))

    @lru_cache(None)
    def last_two(remaining):
        weights = sorted(prod(comb(c, x) for c, x in zip(remaining, row))
                         for row in allocations(sizes[-2], remaining))
        return weights, [0, *accumulate(weights)]

    def tail(remaining, index, limit):
        if limit == 0:
            return 0
        if index == len(sizes) - 2:
            weights, cumulative = last_two(remaining)
            return cumulative[bisect_right(weights, limit)]
        total = 0
        for row in allocations(sizes[index], remaining):
            weight = prod(comb(c, x) for c, x in zip(remaining, row))
            total += weight * tail(tuple(c - x for c, x in zip(remaining, row)),
                                   index + 1, limit // weight)
        return total

    observed = prod(prod(comb(c, x) for c, x in zip(
        (sum(col) for col in zip(*rows[i:])), row)) for i, row in enumerate(rows))
    denominator = prod(comb(sum(sizes[i:]), size) for i, size in enumerate(sizes))
    return Fraction(tail(columns, 0, observed), denominator)


def results():
    counts = json.loads((ROOT / "counts.json").read_text())
    treated, control = counts["hps_hormone"], counts["hps_vehicle"]
    scenarios = []
    for s, t in product(range(0, sum(treated) + 1, 2), range(0, sum(control) + 1, 2)):
        nt, nc = (sum(treated) + s) // 2, (sum(control) + t) // 2
        treatment = {w[0] + w[-1]: w for w in configurations(treated, s)}
        vehicle = {w[0] + w[-1]: w for w in configurations(control, t)}
        low = min(treatment), max(vehicle)
        high = max(treatment), min(vehicle)
        scenarios.append({
            "singletons": [s, t], "animals": [nt, nc],
            "risk_difference": [str(Fraction(a, nt) - Fraction(b, nc)) for a, b in (low, high)],
            "attainable_success_counts": [sorted(treatment), sorted(vehicle)],
            "endpoint_witnesses": [[treatment[a], vehicle[b]] for a, b in (low, high)],
        })
    tipping_signatures = []
    for s in range(0, 5, 2):
        t = 4 - s
        nt, nc = (sum(treated) + s) // 2, (sum(control) + t) // 2
        for a, b in product(configurations(treated, s), configurations(control, t)):
            ra, rb = Fraction(a[0] + a[-1], nt), Fraction(b[0] + b[-1], nc)
            if ra <= rb:
                tipping_signatures.append([s, t, a[3], a[-1], b[3], b[-1], str(ra - rb)])
    tipping_signatures = sorted(set(map(tuple, tipping_signatures)))
    ps = [[a, b, str(exact([[a, 9-a], [b, 5-b]]))]
          for a, b in product(*scenarios[0]["attainable_success_counts"])]
    return {
        "counts": counts, "scenarios": scenarios,
        "four_singleton_nonpositive_signatures": tipping_signatures,
        "exploratory_animal_fisher_complete": ps,
        "exploratory_animal_fisher_range": [
            str(f(values)) for f in (min, max)
            for values in [[Fraction(entry[-1]) for entry in ps]]
        ],
        "limb_exact_within_hps": str(exact([treated, control])),
        "limb_exact_global": str(exact(list(counts.values()))),
    }


if __name__ == "__main__":
    print(json.dumps(results(), indent=2))
