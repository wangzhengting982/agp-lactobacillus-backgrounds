"""Identify the two focal ASVs and report exact forward/reverse matches in GTDB r202."""
import csv
import io
import tarfile

import numpy as np

from cohort import args, dest
from screen_species import candidate_data, gen, mat, personidx, seq, target_data
from stats import fasta

candidate = "Acidaminococcus intestini"
target = "Ligilactobacillus ruminis"
counts = {candidate: candidate_data[("Acidaminococcus [unclassified species]", candidate)],
          target: target_data[target]}
queries = {}
for species, values in counts.items():
    genus = species.split()[0]
    rows = np.flatnonzero(gen.eq(genus).fillna(False).to_numpy(dtype=bool))
    (row,) = [r for r in rows if np.array_equal(mat[r, personidx].toarray().ravel(), values.to_numpy())]
    forward = seq[row]
    queries[species] = (forward, forward.translate(str.maketrans("ACGT", "TGCA"))[::-1])

matches = []
with tarfile.open(args.reference) as archive:
    entry = next(m for m in archive if m.isfile())
    for header, dna in fasta(io.TextIOWrapper(archive.extractfile(entry), encoding="utf-8")):
        for species, (forward, reverse) in queries.items():
            if forward in dna or reverse in dna:
                actual_species = header.split("s__")[1].split(" [")[0]
                if actual_species != species:
                    raise ValueError(f"Ambiguous species assignment for {forward}: {actual_species}")
                orientation = "forward" if forward in dna else "reverse_complement"
                matches.append((species, forward, len(forward), header.split()[0], orientation, header))
if {row[0] for row in matches} != set(queries):
    raise ValueError("A focal species has no reference match.")
with (dest / "ASV_reference.tsv").open("w", encoding="utf-8", newline="") as f:
    writer = csv.writer(f, delimiter="\t", lineterminator="\n")
    writer.writerow(["species", "ASV_5to3", "nt", "reference_ID", "orientation", "GTDB_r202_header"])
    writer.writerows(matches)
