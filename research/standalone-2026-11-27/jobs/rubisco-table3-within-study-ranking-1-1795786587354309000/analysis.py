"""Score fixed Table 3 predictions using publication-local S1 labels."""
import csv
import json
import math
from collections import defaultdict
from decimal import Decimal
from itertools import combinations
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parent
ENDPOINTS = ("S", "KC")


def rows(name):
    with (ROOT / "sources" / (name + ".csv")).open(newline="") as file:
        return list(csv.DictReader(file))


def study(row):
    # S1 misassigns the Occhialini PMID to the Whitney article.
    if row["short_ref"] == "Whitney 2001":
        return "11439139"
    # S1 assigns consecutive page-based DOIs to entries from this one paper.
    if row["short_ref"] == "Kane 1994":
        return "10.1071/pp9940449"
    reference = row["pmid_or_doi"].lower().removeprefix("https://doi.org/")
    return reference if reference not in ("none", "") else None


def load():
    measurements = [r for r in rows("flamholz_dataset_S1")
                    if (r["primary"], r["mutant"]) == ("1", "0")]
    accession = {r["species"].strip(): r["uniprot_accession"]
                 for r in rows("flamholz_rubisco_wt_meta")}
    predictions, archived, local, names, source_rows = {}, {}, {}, {}, {}
    duplicates = set()
    for endpoint in ENDPOINTS:
        pred = rows("pred_" + endpoint)
        score_rows = defaultdict(list)
        archived[endpoint] = {}
        for row in pred:
            species = row["species"]
            target = Decimal(row["y_true"])
            assert archived[endpoint].setdefault(species, target) == target
            score_rows[species].append(Decimal(row["y_pred"]))
        duplicates.update(s for s, values in score_rows.items() if len(values) > 1)
        predictions[endpoint] = {s: median(values) for s, values in score_rows.items()}
        grouped, pooled = defaultdict(lambda: defaultdict(list)), defaultdict(list)
        for row in measurements:
            species = row["species"]
            if species not in predictions[endpoint] or not row[endpoint]:
                continue
            value = Decimal(row[endpoint])
            pooled[species].append(value)
            publication = study(row)
            if publication and value.is_finite() and value > 0:
                names[publication] = row["short_ref"]
                grouped[publication][species].append(value)
        for species, target in archived[endpoint].items():
            assert math.isclose(math.log10(median(pooled[species])), float(target),
                                rel_tol=0, abs_tol=1e-12), (endpoint, species)
        source_rows[endpoint] = grouped
        local[endpoint] = {p: {s: median(v) for s, v in group.items()}
                           for p, group in grouped.items()}
    by_accession = defaultdict(set)
    for species in predictions["S"].keys() | predictions["KC"].keys():
        by_accession[accession[species.strip()]].add(species)
    ambiguous = sorted(sorted(group) for group in by_accession.values() if len(group) > 1)
    return predictions, archived, local, names, source_rows, ambiguous, duplicates


def count_pairs(labels, predictions, other=None):
    counts = dict(concordant=0, discordant=0, observed_tie=0,
                  predicted_tie=0, both_tie=0, other_observed_tie=0)
    for left, right in combinations(sorted(labels), 2):
        x, y = labels[left] - labels[right], predictions[left] - predictions[right]
        if not x:
            counts["observed_tie" if y else "both_tie"] += 1
        elif other is not None and other[left] == other[right]:
            counts["other_observed_tie"] += 1
        elif not y:
            counts["predicted_tie"] += 1
        elif (x > 0) == (y > 0):
            counts["concordant"] += 1
        else:
            counts["discordant"] += 1
    eligible = counts["concordant"] + counts["discordant"] + counts["predicted_tie"]
    return {**counts, "pairs": sum(counts.values()), "eligible_pairs": eligible,
            "enzymes": len(labels),
            "score": (counts["concordant"] + 0.5 * counts["predicted_tie"])
            / eligible if eligible else None}


def summarize(labels, raw, prediction, archived, names, other=None, min_enzymes=2):
    studies = {}
    union = set()
    for paper, panel in sorted(labels.items()):
        if len(panel) < min_enzymes:
            continue
        metrics = count_pairs(panel, prediction, other[paper] if other else None)
        if metrics["score"] is not None:
            studies[paper] = {"name": names[paper], **metrics,
                              "measurement_rows": sum(len(raw[paper][s]) for s in panel)}
            union.update(panel)
    scores = {paper: item["score"] for paper, item in studies.items()}
    total = sum(item["eligible_pairs"] for item in studies.values())
    # Median of study-specific medians, one per species in contributing panels.
    local_pool = {s: median(panel[s] for paper, panel in labels.items()
                            if paper in studies and s in panel) for s in union}
    return {
        "studies": studies, "n_studies": len(studies), "n_enzymes": len(union),
        "pairs": sum(item["pairs"] for item in studies.values()),
        "eligible_pairs": total, "macro": mean(scores.values()),
        "pair_weighted": sum(item["score"] * item["eligible_pairs"]
                             for item in studies.values()) / total,
        "loo": {p: mean(v for q, v in scores.items() if q != p) for p in scores},
        "pooled_archived": count_pairs({s: archived[s] for s in union}, prediction),
        "pooled_local": count_pairs(local_pool, prediction),
    }


def calculate():
    predictions, archived, local, names, raw, ambiguous, duplicates = load()
    results = {"accession_collision_groups": ambiguous,
               "duplicate_prediction_species": sorted(duplicates)}
    for mode in ("endpoint_specific", "matched", "unique_accession", "matched_unique_accession",
                 "median_duplicate_scores", "matched_median_duplicate_scores",
                 "matched_joint_untied", "matched_minimum_three"):
        shared = mode.startswith("matched")
        excluded = set() if "median_duplicate" in mode else set(duplicates)
        if "unique" in mode:
            excluded.update(s for group in ambiguous for s in group)
        panels = {}
        for endpoint, study_labels in local.items():
            other = local["KC" if endpoint == "S" else "S"]
            panels[endpoint] = {
                p: {s: value for s, value in panel.items()
                    if s not in excluded and (not shared or s in other.get(p, {}))}
                for p, panel in study_labels.items()
            }
        if shared:
            common = panels["S"].keys() & panels["KC"].keys()
            usable = [p for p in common if all(
                len(set(panels[e][p].values())) > 1 for e in ENDPOINTS)]
            panels = {e: {p: panels[e][p] for p in usable} for e in ENDPOINTS}
        outcome = {}
        for e, other_endpoint in (("S", "KC"), ("KC", "S")):
            outcome[e] = summarize(
                panels[e], raw[e], predictions[e], archived[e], names,
                other=panels[other_endpoint] if mode == "matched_joint_untied" else None,
                min_enzymes=3 if mode == "matched_minimum_three" else 2,
            )
        s, kc = (outcome[e] for e in ENDPOINTS)
        outcome["delta"] = {key: s[key] - kc[key] for key in ("macro", "pair_weighted")}
        for key in ("pooled_archived", "pooled_local"):
            outcome["delta"][key] = s[key]["score"] - kc[key]["score"]
        outcome["delta"]["loo"] = {
            p: s["loo"].get(p, s["macro"]) - kc["loo"].get(p, kc["macro"])
            for p in s["loo"].keys() | kc["loo"].keys()
        }
        results[mode] = outcome
    return results


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(calculate(), indent=2, sort_keys=True) + "\n")
