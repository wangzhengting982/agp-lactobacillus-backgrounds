"""Tabulate uracil exchange gene fields and SBML reaction associations in Figure 4."""
import csv
import hashlib
import itertools
from pathlib import Path
from xml.etree import ElementTree as ET


BASE = Path(__file__).resolve().parent
REACTIONS = {
    "R_rxn01366_c0": "uridine phosphorylase",
    "R_rxn00711_c0": "uracil phosphoribosyltransferase",
    "R_rxn05197_c0": "uracil permease",
}


def read_table(name):
    with (BASE / name).open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_table(name, rows):
    with (BASE / name).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def gene_ref(node):
    return next(v for k, v in node.attrib.items() if k.split("}")[-1] == "geneProduct")


def main():
    assemblies = read_table("assemblies.tsv")
    hashes = {r["model_id"]: r["sha256"] for r in read_table("model_hashes.tsv")}
    model_rows = []
    for model in assemblies:
        mid = model["model_id"]
        blob = (BASE / "models" / (mid + ".xml")).read_bytes()
        assert hashlib.sha256(blob).hexdigest() == hashes[mid], mid
        xml = ET.fromstring(blob)
        reactions = {r.get("id"): r for r in xml.findall(".//{*}reaction") if r.get("id") in REACTIONS}
        for rid, term in REACTIONS.items():
            reaction = reactions.get(rid)
            refs = [] if reaction is None else reaction.findall(".//{*}geneProductRef")
            ids = sorted({gene_ref(n) for n in refs})
            model_rows.append(dict(group=model["group"], model_id=mid, reaction_id=rid, description=term,
                                   present=int(reaction is not None), has_gene_rule=int(bool(ids)),
                                   model_gene_ids=";".join(ids)))

    group_a, group_b = ([r["model_id"] for r in assemblies if r["group"] == g] for g in "AB")
    expected = set(itertools.product(group_a, group_b))
    full = read_table("full.tsv")
    pairs = read_table("pairs.tsv")
    for table in (full, pairs):
        assert len(table) == len(expected) == 450
        assert {(r["species_a"],r["species_b"]) for r in table} == expected
    exchange_rows = []
    for row in full:
        for prefix in ("a_to_b", "b_to_a"):
            fields = ["metabolites","donor_genes","receiver_genes","inferred","low_confidence"]
            parallel = [row[prefix+"_"+f].split(";") for f in fields]
            assert len({len(x) for x in parallel}) == 1
            for metabolite, donor, receiver, inferred, low in zip(*parallel):
                if metabolite == "M_cpd00092_e0" and inferred == "false":
                    exchange_rows.append(dict(species_a=row["species_a"], species_b=row["species_b"],
                                              direction=prefix, donor_genes=donor, receiver_genes=receiver,
                                              low_confidence=low))
    assert len(exchange_rows) == 450 and all(r["direction"]=="a_to_b" for r in exchange_rows)
    assert {(r["species_a"],r["species_b"]) for r in exchange_rows} == expected
    receiver_ids = {r["species_b"] for r in exchange_rows if r["receiver_genes"]}
    assert sum(bool(r["receiver_genes"]) for r in exchange_rows) == 18 and len(receiver_ids)==2
    assert not any(r["donor_genes"] for r in exchange_rows)
    transport = {r["model_id"]:r for r in model_rows if r["reaction_id"]=="R_rxn05197_c0"}
    for r in exchange_rows:
        if r["receiver_genes"]:
            assert "G_"+r["receiver_genes"] in transport[r["species_b"]]["model_gene_ids"].split(";")
    for group, reaction, expected_count in [("A","R_rxn01366_c0",9),("B","R_rxn00711_c0",50)]:
        assert sum(r["has_gene_rule"] for r in model_rows if r["group"]==group and r["reaction_id"]==reaction)==expected_count
    write_table("uracil_model_gene_rules.tsv", model_rows)
    write_table("uracil_exchange_genes.tsv", exchange_rows)
    print("Verified 59 SBML models and 450 native pair records. Release: 0/450; uptake: 18/450 in 2 models.")


if __name__ == "__main__":
    main()
