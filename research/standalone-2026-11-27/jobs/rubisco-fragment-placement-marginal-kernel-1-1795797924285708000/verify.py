"""Replay the nested fits with direct linear solves and audit the recorded claims."""
import json
from pathlib import Path

from analysis import calculate


def gain(data, mode):
    scores = data[mode]["summary"]["without_kubien"]
    return scores["tree_esm"]["publication"] - scores["tree"]["publication"]


def main():
    recorded = json.loads(Path("results.json").read_text())
    fresh = json.loads(json.dumps(calculate(solve=True)))
    assert fresh.keys() == recorded.keys()
    for mode in ("single", "sampled", "exact"):
        assert fresh[mode] == recorded[mode], mode
    check = fresh["kernel_check"]
    ref = recorded["kernel_check"]
    assert check["seed"] == ref["seed"] and check["draws"] == ref["draws"]
    assert abs(check["max_absolute_mc_error"] - ref["max_absolute_mc_error"]) < 1e-10
    assert check["max_absolute_mc_error"] < 0.01
    assert abs(gain(fresh, "single") - 0.050257312) < 1e-8
    for mode in ("sampled", "exact"):
        assert 0.035 < gain(fresh, mode) < 0.037
        scores = fresh[mode]["summary"]["without_kubien"]
        assert scores["tree_trimer"]["publication"] > scores["tree_esm"]["publication"]
        assert max(scores, key=lambda m: scores[m]["pair"]) == "neighbor"
    print({mode: gain(fresh, mode) for mode in ("single", "sampled", "exact")})


if __name__ == "__main__":
    main()
