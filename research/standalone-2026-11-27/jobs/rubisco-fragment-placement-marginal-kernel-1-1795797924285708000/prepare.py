"""Lock the inherited cohort and split the released sequences for alignment."""
import hashlib
import json
from pathlib import Path

import numpy as np

import inherited as old
import matched as prior

def inputs():
    data = prior.data()
    keys, groups, x, _, refs, rows, panels = data
    plants = old.sequence_inputs(keys)
    sequences = dict(enumerate(dict.fromkeys(plants.values())))
    lock = {
        "row_to_tip": {keys[i]: f"tip{list(sequences.values()).index(seq)}"
                       for i, seq in plants.items()},
        "embedding_sha256": hashlib.sha256(x.astype("<f8").tobytes()).hexdigest(),
        "panels": {},
    }
    for paper, (test, obs, left, right) in old.panels_for_plants(panels, plants):
        blocked = {groups[i] for i in panels[paper][0]}
        lock["panels"][paper] = {
            "test": [keys[i] for i in test],
            "pairs": np.column_stack((left, right)).tolist(),
            "observed": obs.tolist(),
            "train": {endpoint: {keys[i]: v for i, v in
                                 prior.labels(rows, endpoint, paper, refs[paper],
                                              blocked, groups).items() if i in plants}
                      for endpoint in prior.ENDS},
        }
    return data, sequences, lock

if __name__ == "__main__":
    _, sequences, lock = inputs()
    Path("cohort.json").write_text(json.dumps(lock, indent=2) + "\n")
    for full, name in ((True, "reference"), (False, "fragments")):
        Path(f"tree/{name}.fa").write_text("".join(
            f">tip{i}\n{s}\n" for i, s in sequences.items() if (len(s) >= 440) == full))
