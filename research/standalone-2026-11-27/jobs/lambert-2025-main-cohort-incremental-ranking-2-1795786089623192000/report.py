"""Render the key results in a readable report and construct the submission claim."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
METHODS = ("base", "distance", "depth", "DCA", "SB", "neighbor")
SCENARIO_LABELS = {
    "primary": "Fixed primary",
    "related": "Related training excluded",
    "no_depth": "Matched without depth",
    "threshold_low": "Activity cutoff −3.06",
    "threshold_high": "Activity cutoff −2.46",
    "discordant_zero": "Discordant vote 0",
    "discordant_one": "Discordant vote 1",
}


def pp(value, signed=False):
    return format(100 * value, "+.2f" if signed else ".2f")


def claim(result):
    primary = result["majority"]["primary"]
    both = primary["all"]
    joint = sum(all(fold["scenarios"]["primary"]["rankings"][method]["gain"] >= 0.05 - 1e-12
                    for method in ("base", "neighbor"))
                for fold in result["folds"].values())
    ceilings = sum(any(rank["decision"] == "ceiling_limited"
                       for name, rank in fold["scenarios"]["primary"]["rankings"].items()
                       if name != "augmented") for fold in result["folds"].values())
    return (
        f"Among 23,334 exact genotypes in nine pre-existing T37C generator holdouts, "
        f"the frozen-score model gained at least five percentage points at the fixed top-decile budget "
        f"in {primary['base']['observed']}/9 folds against matched distance and depth and "
        f"{primary['neighbor']['observed']}/9 against 20-nearest labeled genotypes "
        f"(median gains {pp(primary['base']['median_gain'], True)} and "
        f"{pp(primary['neighbor']['median_gain'], True)} points), and against both together in {joint}/9. "
        f"It cleared all six references in "
        f"{both['observed']}/9 folds (median gain over the best reference "
        f"{pp(both['median_gain'], True)} points). Attainable precision alone prevented "
        f"a five-point gain over at least one reference in {ceilings}/9 folds. "
        f"The paired majority decision across all references was {both['decision'].replace('_', ' ')}."
    )


def render(result):
    lines = [
        "# Which ranking improves top-decile review of the measured T37C libraries?",
        "",
        claim(result),
        "",
        "The unit is one exact genotype with an eligible pooled self-splicing measurement. "
        "The archive audit matched 23,487 generated T37C rows to assay counts and activity by assay ID "
        "and reconciled their exact sequences against the FASTA. Eight suffixed assay IDs in the database "
        "used the identical genotype of an unsuffixed FASTA entry. Their assay counts remained attached "
        "to the original assay ID. Genotype matching recovered deposited scores for all eight. "
        "Removing the 145 reference-ineligible rows leaves 23,342 rows for 23,334 genotypes, "
        "with 5,831.5 positive votes. There were 8,828 retained zero-selected and 4,244 retained "
        "one-to-four-selected rows, all negative, and no missing activities among eligible rows with ≥5 selected reads. "
        "The primary endpoint has one half vote. Both DCA temperatures share a fold. "
        "There are zero eligible genotypes with cross-fold membership. "
        "The 733 CHI rows contributed sequences to the distance panel only. "
        "The other 22,077 rows from alternate conditions were excluded.",
        "",
        "## Primary fold results",
        "",
        "Precision, prevalence and ceilings are percentages. Each comparator has full fold coverage. "
        "The last column is the score combination minus the best comparator in percentage points.",
        "",
        "| Fold | N | Slots | Positive votes | Prevalence | Ceiling | Score combination | Base | Distance | Depth | DCA | SB | Neighbor | Gain vs best |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for family, fold in result["folds"].items():
        s = fold["scenarios"]["primary"]
        rankings = s["rankings"]
        cells = [family, fold["n"], fold["budget"], s["positive_votes"], pp(s["prevalence"]), pp(s["attainable"])]
        cells.extend(pp(rankings[key]["precision"]) for key in ("augmented", *METHODS))
        cells.append(pp(min(rankings[key]["gain"] for key in METHODS), True))
        lines.append("| " + " | ".join(map(str, cells)) + " |")

    lines.extend([
        "",
        "For each paired contrast below, the cells give gain, ceiling headroom and the decision. "
        "Both quantities are in percentage points. C means ceiling-limited, I means indeterminate, "
        "S means supported, and B means the upper bound is below five. Pointwise and simultaneous "
        "intervals plus average precision for every comparator are in `results.json`.",
        "",
        "| Fold | Base | Distance | Depth | DCA | SB | Neighbor |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ])
    verdict = {"ceiling_limited": "C", "indeterminate": "I", "supported": "S", "below_margin": "B"}
    for family, fold in result["folds"].items():
        r = fold["scenarios"]["primary"]["rankings"]
        cells = [f"{pp(r[k]['gain'], True)} / {pp(r[k]['headroom'])} {verdict[r[k]['decision']]}" for k in METHODS]
        lines.append("| " + " | ".join([family, *cells]) + " |")

    lines.extend([
        "",
        "### Average precision",
        "",
        "Values are percentages. Average precision integrates the complete ranking "
        "and can improve even where the fixed budget leaves little headroom.",
        "",
        "| Fold | Score combination | Base | Distance | Depth | DCA | SB | Neighbor |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ])
    for family, fold in result["folds"].items():
        ranks = fold["scenarios"]["primary"]["rankings"]
        lines.append("| " + " | ".join([family, *(pp(ranks[name]["average_precision"])
                                                  for name in ("augmented", *METHODS))]) + " |")

    lines.extend([
        "",
        "## Labeled-neighbor support across full test folds",
        "",
        "Within each split, nearest distance and tied support refer to the closest labeled training distance. "
        "The neighborhood includes everyone at or inside the twentieth-neighbor distance. "
        "The last column counts queries for which the rule reaches outside five substitutions.",
        "",
        "| Fold | Training split | Nearest distance min / median | Nearest tie count median | 20th distance median | Included median / max | Queries with <20 within five |",
        "| --- | --- | ---: | ---: | ---: | ---: | ---: |",
    ])
    for family, fold in result["folds"].items():
        for split, stats in fold["neighbor_support"].items():
            first, tie = stats["nearest_distance"], stats["nearest_tie_count"]
            kth, included = stats["twentieth_distance"], stats["included_count"]
            cells = [family, split, f"{first['min']:g} / {first['median']:g}", f"{tie['median']:g}",
                     f"{kth['median']:g}", f"{included['median']:g} / {included['max']:g}",
                     str(stats["fewer_than_20_within_five"])]
            lines.append("| " + " | ".join(cells) + " |")

    lines.extend([
        "",
        "## Sensitivities",
        "",
        "Each cell gives the number of folds with a realized gain of five points or more and "
        "the median paired gain in points. The no-depth comparison uses only the matched sequence-distance reference. "
        "The related-training setting leaves the original test libraries in place. "
        "The two activity displacements are sensitivity thresholds around the archive cutoff. "
        "They leave the reference-read eligibility, selected-read minimum and review budget fixed.",
        "",
        "| Scenario | Matched base | Neighbor | All available |",
        "| --- | ---: | ---: | ---: |",
    ])
    for k, caption in SCENARIO_LABELS.items():
        summaries = result["majority"][k]
        comp = "distance" if k == "no_depth" else "base"
        cells = [f"{summaries[key]['observed']}/9, {pp(summaries[key]['median_gain'], True)}"
                 if key in summaries else "—" for key in (comp, "neighbor", "all")]
        lines.append("| " + " | ".join([caption, *cells]) + " |")
    lines.extend([
        "",
        "With reference depth removed, scores gained a median of 1.53 points against the matched distance reference. "
        "All seven ≥5-point gains against the primary matched baseline had their largest positive contribution "
        "in the ≥1,000-read band. This decomposition reflects which records each ranking placed within the budget.",
        "",
        "### Depth-stratified contribution to the primary contrast",
        "",
        "The three values per reference are additive percentage-point contributions from depth "
        "5–99, 100–999 and ≥1000, respectively. The rankings and global review budget stay fixed. "
        "Selected precision and slot allocations within each band, with fold-specific denominators, "
        "are in `results.json`. A band with zero slots for a ranking has undefined selected precision.",
        "",
        "| Fold | Gain vs base by depth | Gain vs neighbor by depth | Gain vs best by depth |",
        "| --- | --- | --- | --- |",
    ])
    for family, fold in result["folds"].items():
        r = fold["scenarios"]["primary"]["rankings"]
        best = max(METHODS, key=lambda key: r[key]["precision"])
        cells = [" / ".join(pp(s["rankings"][key]["gain_contribution"], True) for s in fold["strata"])
                 for key in ("base", "neighbor", best)]
        lines.append("| " + " | ".join([family, *cells]) + " |")

    lines.extend([
        "",
        "## Interpretation and limits",
        "",
        "Reference depth is known for the already sequenced pre-reaction pool. "
        "It is involved in eligibility and the normalization used to define activity, "
        "and may be unavailable for a prospective sequence-only decision.",
        "",
        "Test folds are genotype-disjoint. Clustering for paired uncertainty treats paths of ≤5-substitution links "
        "within a fold as dependent and holds trained rankings and budget weights fixed. "
        "The resulting intervals are approximate. The largest components in DCA and DCA-SB "
        "contain 1,583 of 4,707 and 1,231 of 4,190 genotypes, respectively. "
        "The Bonferroni divisor of 63 is conservative for the 54 primary contrasts. "
        "They do not model uncertainty in the assay, cross-fold training overlap or generator selection. "
        "The finite-library differences, headroom and budget are arithmetic properties of these measured records. "
        "The ranking applies to the selected T37C libraries. The assay endpoint is pooled self-splicing positivity.",
        "",
        "The primary study compares activity across generative libraries, and Supplementary Fig. 7 gives "
        "marginal associations between deposited scores and activity. The 2022 neutral-network study compares "
        "nearest neighbors and logistic regression on a different ribozyme and split. The later feedback paper "
        "uses some of the Lambert assay evidence to refit models and tests new sequences. "
        "The fixed-test comparison asks which ranking to use on the same already measured genotype sets and budget. "
        "The pilot supplies the distance/depth comparison, and the added references alter the decision about "
        "how to interpret that gain. See [Lambert et al.](https://doi.org/10.1038/s41467-025-63151-5), "
        "[the frozen deposit](https://zenodo.org/records/16531362), "
        "[neutral-network study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9385714/) and "
        "[experimental feedback](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407104/).",
        "",
        "The frozen recipe is in [prespec.md](prespec.md). Setup, licenses and download provenance "
        "are in [provenance.md](provenance.md). Run `sh verify-environment.sh` after setup.",
        "",
    ])
    return "\n".join(lines)


if __name__ == "__main__":
    result = json.loads((ROOT / "results.json").read_text())
    (ROOT / "report.md").write_text(render(result))
