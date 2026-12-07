"""Extract the two species from the Hou et al. Bracken table and run the within-animal test."""
import argparse
from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

SPECIES = ["Ligilactobacillus ruminis", "Acidaminococcus intestini"]


def build(source, output):
    output.mkdir(parents=True, exist_ok=True)
    abundance = pd.read_csv(source, sep="\t").set_index("name").loc[SPECIES].T
    abundance.index.name = "source_sample"
    metadata = abundance.index.to_series().str.split("_", n=2, expand=True)
    abundance["animal"] = metadata[0]
    abundance["site"] = metadata[1].replace({"Tg": "Oral", "Th": "Oral"})
    abundance["cm"] = pd.to_numeric(metadata[2].str.extract(r"^(\d+)(?:cm)?$", expand=False))
    assert len(abundance) == 66 and abundance.site.isin(["Oral", "E", "S", "SI", "LI"]).all()
    abundance.to_csv(output / "macaque_abundance.tsv", sep="\t")
    results = []
    for animal, group in abundance.query('site == "LI"').groupby("animal"):
        assert sorted(group.cm) == [1, 10, 19, 28, 37, 46, 55]
        a, b = (rankdata(group[species]) - 4 for species in SPECIES)
        observed = a @ b
        count = sum(abs(a @ perm) >= abs(observed) - 1e-12 for perm in permutations(b))
        rho = observed / np.sqrt((a @ a) * (b @ b))
        results.append((animal, len(group), rho, count, 5040, count / 5040))
    columns = ["animal", "n", "rho", "as_or_more_extreme", "permutations", "p_two_sided"]
    pd.DataFrame(results, columns=columns).to_csv(output / "macaque_exact.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="monkey_species_abundance_bracken.tsv")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.source, args.output)
