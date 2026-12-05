"""Check holo ligand side-chain omit density with the Zn scatterer retained."""
from concurrent.futures import ThreadPoolExecutor
from analysis import RUNS, model, omit, refine, residue


def run(spec):
    original = model(spec[0])
    structure = original.clone()
    omit(structure)
    structure[0]["A"].add_residue(residue(original, 301).clone())
    return refine(*spec, "protein_omit_Zn_retained", structure)


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=2) as pool:
        for path in pool.map(run, RUNS[1:]):
            print(path.name, flush=True)
