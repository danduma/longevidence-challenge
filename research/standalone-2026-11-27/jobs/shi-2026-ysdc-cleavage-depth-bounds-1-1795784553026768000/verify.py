"""Independently check sensitivity extrema and replay mass balances."""
import sys
sys.dont_write_bytecode = True

from itertools import product
import json
from math import isclose, sqrt

from digitize import ROOT, digitize


def check(actual, expected):
    assert isclose(actual, expected, rel_tol=1e-11, abs_tol=1e-11), (actual, expected)


def verify():
    saved = json.loads((ROOT / "results.json").read_text())
    order = ["RRRQ R", "RRRQ Q", "QQQR Q", "QQQR R"]
    seqs = ["RRRQ"*3, "QQQR"*3]
    # Build stoichiometric predictions by counting the actual sequences.
    def expected_product(n):
        return ((seqs[0][:n].count("R") / seqs[0][:n].count("Q")) *
                (seqs[1][:n].count("Q") / seqs[1][:n].count("R")))
    check(expected_product(12), 9)
    check(expected_product(10), 16)
    minima = {}
    for trace, (ticks, edges) in digitize().items():
        output = saved[trace]
        assert ticks == output["ticks"]
        assert all(list(v) == output["edges"][k] for k, v in edges.items())
        # OLS independently evaluated from sums of pairwise differences.
        pairs = [(a,b) for a in range(4) for b in range(a)]
        slope = (sum((ticks[a]-ticks[b])*(a-b) for a,b in pairs) /
                 sum((ticks[a]-ticks[b])**2 for a,b in pairs))
        intercept = sum(i - slope*y for i,y in enumerate(ticks))/4
        for actual, want in zip(output["log10_axis"], (slope,intercept)):
            check(actual, want)

        def value(y):
            return 10**(intercept+slope*y)

        for key, (bar,cap) in edges.items():
            check(output["concentrations"][key]["mean_uM"], value(bar))
            check(output["concentrations"][key]["sd_uM"], value(cap)-value(bar))
        for name, delta, span in [("means",0,False),("pixel_only",2,False),
                                   ("sd_only",0,True),("combined",2,True)]:
            endpoints = []
            for k in order:
                bar, cap = edges[k]
                m1,m2 = value(bar+delta), value(bar-delta)
                c1,c2 = value(cap+delta), value(cap-delta)
                # Enumerate vertices of the rectangle clipped to cap >= mean.
                vertices = list(product((m1,m2),(c1,c2)))
                vertices += [(u,u) for u in (max(m1,c1), min(m2,c2))
                             if m1 <= u <= m2 and c1 <= u <= c2]
                extrema = [m+s*(c-m) for m,c in vertices if c >= m
                           for s in (-1,1)] if span else [m1,m2]
                assert min(extrema) > 0
                endpoints.append((min(extrema),max(extrema)))
            lower, corner = min((a*c/(b*d), (a,b,c,d))
                                for a,b,c,d in product(*endpoints))
            result = output["sensitivity"][name]
            for actual, want in zip(result["extreme_uM_dominant_minority_order"], corner):
                check(actual, want)
            check(result["product_lower"], lower)
            check(result["required_relative_response_contrast_9"], lower/expected_product(12))
            check(result["required_symmetric_factor_9"], sqrt(lower/expected_product(12)))
            check(result["required_relative_response_contrast_16"], lower/expected_product(10))
            assert lower > expected_product(10)
            minima[name] = min(minima.get(name, lower), lower)
        for seq, keys in zip(seqs, (order[:2],order[2:])):
            record = output["examples"][seq[:4]]
            want = [value(edges[k][0]) for k in keys]
            for label, lengths in (("zero_completion", (0,3,4)), ("max_completion",(0,3,12))):
                weights = record[f"unit_recovery_{label}_prefix_"+"_".join(map(str,lengths))+"_uM"]
                assert all(w >= 0 for w in weights)
                check(sum(weights),160)
                for k, m in zip(keys, want):
                    check(sum(w*seq[:j].count(k[-1]) for w,j in zip(weights,lengths)),m)
                if label == "max_completion":
                    check(weights[-1]/160,record["unit_recovery_complete_fraction_max"])
            for label,n in [("full_conversion",12),("terminal_retention",10)]:
                rec = record[f"{label}_recovery_dominant_minority"]
                for r,k,m in zip(rec,keys,want):
                    assert 0 < r <= 1
                    check(160 * seq[:n].count(k[-1]) * r, m)
            check(record["unit_recovery_terminal_dipeptide_fraction_max"],
                  want[1]/(160*seq[:10].count(keys[1][-1])))
    assert minima["combined"] < min(minima["sd_only"], minima["pixel_only"])
    print("Verified 2 digitizations, 8 sensitivity extrema and both endpoint witnesses.")
    print("Conservative product minima:", {k:round(v,3) for k,v in minima.items()})


if __name__ == "__main__":
    verify()
