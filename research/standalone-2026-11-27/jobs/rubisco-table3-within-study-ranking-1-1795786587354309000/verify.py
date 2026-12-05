"""Independent pair enumeration against pristine predictions and upstream S1."""
from collections import Counter
import csv
from decimal import Decimal
from fractions import Fraction
from itertools import product
from math import isclose, log10, sqrt
import json
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
ENDS = ("S", "KC")


def read(name):
    with (SOURCE / name).open(newline="") as file:
        return list(csv.DictReader(file))


def centered_ranks(values):
    counts = Counter(values)
    above = len(values)
    ranks = {}
    for value in sorted(counts, reverse=True):
        size = counts[value]
        ranks[value] = above - (size - 1) / 2 - (len(values) + 1) / 2
        above -= size
    return [ranks[value] for value in values]


def check_archive_metrics(archive):
    metrics = {r["target"]: r for r in read("summary_nestedcv.csv")}
    for endpoint, rows in archive.items():
        observed, predicted = [
            centered_ranks([Decimal(row[key]) for row in rows])
            for key in ("y_true", "y_pred")
        ]
        number = sum(a*b for a, b in zip(observed, predicted))
        denominator = sqrt(sum(a*a for a in observed) * sum(b*b for b in predicted))
        assert isclose(number / denominator, float(metrics[endpoint]["spearman"]),
                       rel_tol=0, abs_tol=1e-13)


def score(observed, predicted, joint=None):
    tally = dict.fromkeys(("concordant", "discordant", "predicted_tie", "observed_tie",
                          "both_tie", "other_observed_tie"), 0)
    for a, b in product(observed, repeat=2):
        if a >= b:
            continue
        obs = (observed[a] > observed[b]) - (observed[a] < observed[b])
        pred = (predicted[a] > predicted[b]) - (predicted[a] < predicted[b])
        if not obs:
            label = "observed_tie" if pred else "both_tie"
        elif joint is not None and joint[a] == joint[b]:
            label = "other_observed_tie"
        else:
            label = {-1: "discordant", 0: "predicted_tie", 1: "concordant"}[obs * pred]
        tally[label] += 1
    c, d, t = (tally[k] for k in ("concordant", "discordant", "predicted_tie"))
    eligible = c + d + t
    return dict(tally, eligible_pairs=eligible, pairs=sum(tally.values()),
                enzymes=len(observed), score=Fraction(2*c+t, 2*eligible) if eligible else None)


def check(actual, expected):
    if isinstance(expected, Fraction):
        assert isclose(actual, float(expected), rel_tol=0, abs_tol=1e-14), (actual, expected)
    else:
        assert actual == expected, (actual, expected)


def check_fields(actual, expected):
    for key, value in expected.items():
        check(actual[key], value)


def main():
    assert (SOURCE / "original-S1.csv").read_bytes() == (SOURCE / "flamholz_dataset_S1.csv").read_bytes()
    expected = json.loads((ROOT / "results.json").read_text())
    archive = {e: read(f"pred_{e}.csv") for e in ENDS}
    assert [len(archive[e]) for e in ENDS] == [183, 197]
    check_archive_metrics(archive)
    duplicate = {s for e in ENDS for s, n in Counter(
        r["species"] for r in archive[e]).items() if n > 1}
    check(expected["duplicate_prediction_species"], sorted(duplicate))
    known = {r["species"] for e in ENDS for r in archive[e]}
    metadata = read("flamholz_rubisco_wt_meta.csv")
    accession = {}
    for species in known:
        mappings = {r["uniprot_accession"] for r in metadata
                    if r["species"].strip() == species.strip()}
        assert len(mappings) == 1
        accession[species] = mappings.pop()
    conflicts = [[s for s in sorted(known) if accession[s] == a] for a in set(accession.values())]
    conflicts = sorted(group for group in conflicts if len(group) >= 2)
    check(expected["accession_collision_groups"], conflicts)
    usable = [r for r in read("original-S1.csv") if r["primary"] == "1" and r["mutant"] == "0"]
    aliases = {"Kane 1994": "10.1071/pp9940449", "Whitney 2001": "11439139"}
    observed = {e: {} for e in ENDS}
    raw = {e: {} for e in ENDS}
    archived, scores = {}, {}
    for e in ENDS:
        archived[e] = {r["species"]: Fraction(r["y_true"]) for r in archive[e]}
        scores[e] = {}
        for s, target in archived[e].items():
            matches = [r for r in usable if r["species"] == s and r[e]]
            assert isclose(log10(median(Fraction(r[e]) for r in matches)), float(target),
                           rel_tol=0, abs_tol=1e-12)
            scores[e][s] = median(Fraction(r["y_pred"]) for r in archive[e] if r["species"] == s)
            for match in matches:
                pmid = match["pmid_or_doi"]
                p = aliases.get(match["short_ref"], pmid.casefold().split("doi.org/")[-1])
                amount = Fraction(match[e])
                if p not in ("", "none") and amount > 0:
                    raw[e].setdefault(p, {}).setdefault(s, []).append(amount)
        observed[e] = {p: {s: median(values) for s, values in items.items()}
                       for p, items in raw[e].items()}

    for mode in set(expected) - {"accession_collision_groups", "duplicate_prediction_species"}:
        matched = mode.startswith("matched")
        excluded = set() if "median_duplicate" in mode else duplicate.copy()
        if "unique_accession" in mode:
            excluded |= set(sum(conflicts, []))
        panels = {e: {} for e in ENDS}
        for paper in observed["S"].keys() | observed["KC"].keys():
            species = {e: observed[e].get(paper, {}).keys() - excluded for e in ENDS}
            if matched:
                common = species["S"] & species["KC"]
                species = {e: common for e in ENDS}
            for e in ENDS:
                panels[e][paper] = {s: observed[e][paper][s] for s in species[e]}

        breakdown = {e: {} for e in ENDS}
        for paper in panels["S"]:
            for e, other in (("S", "KC"), ("KC", "S")):
                panel = panels[e][paper]
                if mode == "matched_minimum_three" and len(panel) < 3:
                    continue
                comparison = panels[other][paper]
                if matched and len(set(comparison.values())) < 2:
                    continue
                info = score(panel, scores[e], comparison if mode == "matched_joint_untied" else None)
                if info["score"] is not None:
                    info["measurement_rows"] = sum(len(raw[e][paper][s]) for s in panel)
                    breakdown[e][paper] = info

        macro, loo, pooled, weighted = {}, {}, {}, {}
        for e in ENDS:
            actual = expected[mode][e]
            papers = breakdown[e]
            assert papers.keys() == actual["studies"].keys()
            union = set().union(*(panels[e][p].keys() for p in papers))
            pair_total = sum(v["eligible_pairs"] for v in papers.values())
            for paper, metrics in papers.items():
                check_fields(actual["studies"][paper], metrics)
            values = [v["score"] for v in papers.values()]
            macro[e] = sum(values) / len(values)
            weighted[e] = sum(v["eligible_pairs"] * v["score"] for v in papers.values()) / pair_total
            loo[e] = {p: (sum(values) - v["score"]) / (len(values) - 1)
                      for p, v in papers.items()}
            pooled[e] = {
                "pooled_archived": score({s: archived[e][s] for s in union}, scores[e]),
                "pooled_local": score({s: median(panels[e][p][s] for p in papers
                                                if s in panels[e][p]) for s in union}, scores[e]),
            }
            check_fields(actual, {"n_studies": len(papers), "n_enzymes": len(union),
                                  "pairs": sum(v["pairs"] for v in papers.values()),
                                  "eligible_pairs": pair_total, "macro": macro[e],
                                  "pair_weighted": weighted[e]})
            for kind, value in pooled[e].items():
                check_fields(actual[kind], value)
            assert actual["loo"].keys() == loo[e].keys()
            check_fields(actual["loo"], loo[e])
        delta = expected[mode]["delta"]
        check_fields(delta, {"macro": macro["S"]-macro["KC"],
                             "pair_weighted": weighted["S"]-weighted["KC"],
                             **{p: pooled["S"][p]["score"] - pooled["KC"][p]["score"]
                                for p in pooled["S"]}})
        assert delta["loo"].keys() == loo["S"].keys() | loo["KC"].keys()
        for p in delta["loo"]:
            check(delta["loo"][p], loo["S"].get(p, macro["S"]) - loo["KC"].get(p, macro["KC"]))

        if mode == "matched_joint_untied":
            assert macro["S"] > macro["KC"] and weighted["S"] < weighted["KC"]
            assert min(delta["loo"].values()) > 0
        if mode == "matched_minimum_three":
            assert max(delta["loo"].values()) < 0

    assert set(expected) == {
        "accession_collision_groups", "duplicate_prediction_species", "endpoint_specific",
        "matched", "unique_accession", "matched_unique_accession", "median_duplicate_scores",
        "matched_median_duplicate_scores", "matched_joint_untied", "matched_minimum_three",
    }
    print("Verified archived-label joins, per-study and pooled pair counts, all controls, "
          "leave-one-publication-out scores and the matched weighting dependence.")


if __name__ == "__main__":
    main()
