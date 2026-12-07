"""Join the fitted model and candidate-screen outputs used for Figure 1 and Tables S1–S2."""
import argparse
from pathlib import Path
import pandas as pd


def build(models, abundance, screen, out):
    out.mkdir(parents=True, exist_ok=True)
    def read(path):
        return pd.read_csv(path, sep="\t")
    def save(frame, name):
        frame.to_csv(out / name, sep="\t", index=False, float_format="%.15g")

    presence = read(models / "models.tsv")
    scores = presence.merge(read(abundance / "performance.tsv")[["target", "R2"]], on="target",
                            validate="one_to_one")
    save(scores[["target", "target_present", "n_train", "persons_train", "n_test", "persons_test",
                 "test_events", "AUROC", "R2"]], "genus_models.tsv")
    save(scores[["target", "AUROC", "R2"]].rename(columns={
        "target": "genus", "AUROC": "auroc", "R2": "abundance_r2"}).round(3), "genus_model_scores.tsv")
    genera = read(screen / "species_results.tsv").rename(columns={"target":"target_genus","species":"candidate"})
    genera = genera.assign(level="genus_species", target_species="")
    species = read(screen / "agp.tsv").rename(columns={"genus":"target_genus","target":"target_species"})
    species = species.assign(level="species_species")
    catalog = read(screen / "catalog.tsv")[["feature","species","fraction","n_asvs"]].rename(
        columns={"species":"candidate","fraction":"candidate_read_fraction"})
    combined = pd.concat([genera, species], ignore_index=True).merge(
        catalog, on=["feature","candidate"], how="left", validate="many_to_one")
    assert len(genera) == 178 and len(species) == 672 and combined.candidate_read_fraction.notna().all()
    columns = ["level","target_genus","target_species","candidate","feature","rank","candidate_read_fraction",
               "n_asvs","subset","n","both","candidate_only","target_only","neither","OR","lo","hi",
               "p_pr","q_pr","rho","p_ab","q_ab"]
    save(combined[columns], "screening_tests.tsv")
    save(read(screen / "ranks.tsv"), "top20_microbes.tsv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("models", "abundance", "screen", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    build(args.models, args.abundance, args.screen, args.output)
