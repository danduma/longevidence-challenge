"""Compute Figure 2B sensitivity and conditional mass-balance examples."""
import json
from math import prod, sqrt
from statistics import linear_regression

from digitize import ROOT, digitize

MIXED = ("RRRQ R", "RRRQ Q", "QQQR Q", "QQQR R")
INPUT = 160.0

def analyze():
    reads = {}
    for name, (ticks, edges) in digitize().items():
        slope, intercept = linear_regression(ticks, range(4))

        def concentration(y):
            return 10**(intercept + slope*y)

        points = {key: [concentration(y) for y in pair] for key, pair in edges.items()}
        readings = {key: {"mean_uM": m, "sd_uM": c-m} for key, (m,c) in points.items()}
        bounds = {}
        for label, pixel, sd in (("means", 0, False), ("pixel_only", 2, False),
                                 ("sd_only", 0, True), ("combined", 2, True)):
            extremes = []
            for i, key in enumerate(MIXED):
                y_mean, y_cap = edges[key]
                mean_low = concentration(y_mean+pixel)
                mean_high = concentration(y_mean-pixel)
                cap_high = concentration(y_cap-pixel)
                if sd:
                    # Use the largest feasible cap and a linear concentration excursion.
                    extreme = 2*mean_low-cap_high if i % 2 == 0 else cap_high
                else:
                    extreme = mean_low if i % 2 == 0 else mean_high
                extremes.append(extreme)
            a,b,c,d = extremes
            assert min(extremes) > 0
            product = prod((a/b, c/d))
            bounds[label] = {
                "extreme_uM_dominant_minority_order": extremes,
                "product_lower": product,
                "required_relative_response_contrast_9": product/9,
                "required_symmetric_factor_9": sqrt(product/9),
                "required_relative_response_contrast_16": product/16,
            }
        examples = {}
        for substrate, dominant, minority in (("RRRQ", "R", "Q"), ("QQQR", "Q", "R")):
            d = points[f"{substrate} {dominant}"][0]
            m = points[f"{substrate} {minority}"][0]
            examples[substrate] = {
                "unit_recovery_complete_fraction_max": m/(3*INPUT),
                "unit_recovery_terminal_dipeptide_fraction_max": m/(2*INPUT),
                "unit_recovery_zero_completion_prefix_0_3_4_uM": [INPUT-d/3,d/3-m,m],
                "unit_recovery_max_completion_prefix_0_3_12_uM": [
                    INPUT-d/3+2*m/3, (d-3*m)/3,m/3],
                "full_conversion_recovery_dominant_minority": [d/(9*INPUT),m/(3*INPUT)],
                "terminal_retention_recovery_dominant_minority": [d/(8*INPUT),m/(2*INPUT)],
            }
        reads[name] = {"ticks": ticks, "edges": edges, "log10_axis": [slope,intercept],
                       "concentrations": readings, "sensitivity": bounds, "examples": examples}
    return reads

if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(analyze(), indent=2) + "\n")
