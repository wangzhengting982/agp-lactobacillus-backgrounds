"""Build the figure tables from the two native fast-mic TSV files (Python 3.9+)."""
import csv
from collections import Counter
from decimal import Decimal
from itertools import product
from pathlib import Path
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parent
PAIR = ("species_a", "species_b")
GROWTH = ("growth_a_alone", "growth_b_alone", "growth_a_co", "growth_b_co")


def read(name, sep="\t"):
    with (ROOT / name).open(encoding="utf-8-sig", newline="") as inp:
        return list(csv.DictReader(inp, delimiter=sep))


def save(name, rows):
    with (ROOT / name).open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def by_pair(rows):
    indexed = {(r[PAIR[0]], r[PAIR[1]]): r for r in rows}
    if len(rows) != len(indexed):
        raise ValueError("Duplicate model pair")
    return indexed


def model_names(ids):
    names = {}
    for path in sorted((ROOT / "models").glob("*.xml")):
        for _, node in ElementTree.iterparse(path, events=("end",)):
            if node.tag.endswith("}species") and node.get("id") in ids:
                names[node.get("id")] = node.attrib["name"].removesuffix("-e0")
            node.clear()
        if ids == set(names):
            return names
    raise ValueError(f"Unmapped compounds: {ids-set(names)}")


def main():
    pairs = by_pair(read("pairs.tsv"))
    full = by_pair(read("full.tsv"))
    groups = read("assemblies.tsv")
    expected = set(product(*([r["model_id"] for r in groups if r["group"] == g] for g in "AB")))
    assert len(expected) == 450 and full.keys() == pairs.keys() == expected
    medium = {r["compounds"] for r in read("UDM_seed.csv", ",") if Decimal(r["maxFlux"]) > 0}
    growth, exchanges, rates = [], [], []
    tally = Counter()
    low = Counter()
    for key, row in sorted(pairs.items()):
        other = full[key]
        assert all(row[c] == other[c] for c in (*GROWTH, "benefit_a", "benefit_b", "interaction_type"))
        changes = []
        for s in "ab":
            single = Decimal(row[f"growth_{s}_alone"])
            assert single > 0
            pct = 100 * (Decimal(row[f"growth_{s}_co"]) / single - 1)
            assert abs(pct - 100 * Decimal(row[f"benefit_{s}"])) < Decimal("0.0001")
            changes.append(pct)
        rates.append(changes)
        growth.append(dict(A_intestini=key[0], L_ruminis=key[1], a_solo=row[GROWTH[0]],
            b_solo=row[GROWTH[1]], a_co=row[GROWTH[2]], b_co=row[GROWTH[3]],
            a_change_pct=round(changes[0],8), b_change_pct=round(changes[1],8),
            **{"class":row["interaction_type"]}))
        all_records = 0
        for direction in ("a_to_b","b_to_a"):
            names = ("metabolites","fluxes","donor_genes","receiver_genes","inferred","low_confidence")
            cols = [other[f"{direction}_{n}"].split(";") for n in names]
            if cols[0] == [""]:
                assert all(col == [""] for col in cols)
                continue
            assert len(set(cols[0])) == len(cols[0]) and all(len(c)==len(cols[0]) for c in cols)
            all_records += len(cols[0])
            label = "A_to_B" if direction == "a_to_b" else "B_to_A"
            for mid, flux, donor, receiver, inferred, lc in zip(*cols):
                assert inferred in ("true","false") and lc in ("true","false")
                if inferred == "true":
                    continue
                assert mid.startswith("M_") and mid.endswith("_e0")
                compound = mid[2:-3]
                tally[compound,label]+=1
                low[compound,label]+=int(lc=="true")
                exchanges.append(dict(A=key[0],B=key[1],compound=compound,name="",direction=label,
                    pair_flux=flux,in_UDM=compound in medium,low_conf=lc=="true",
                    donor_genes=donor,receiver_genes=receiver))
        assert all_records == int(row["n_exchanged_metabolites"])
    names = model_names({"M_"+c+"_e0" for c,d in tally})
    for row in exchanges:
        row["name"]=names["M_"+row["compound"]+"_e0"]
    frequency=[]
    for (c,d),n in sorted(tally.items(), key=lambda x:(x[0][1],-x[1],x[0][0])):
        frequency.append(dict(compound=c,name=names["M_"+c+"_e0"],direction=d,
            in_UDM=c in medium,low_conf_pairs=low[c,d],pairs=n,percent=round(100*n/len(pairs),4)))
    thresholds=[]
    for cutoff in (Decimal("0.1"), Decimal("10")):
        high=sum(a>cutoff and b>cutoff for a,b in rates)
        within=sum(abs(a)<=cutoff and abs(b)<=cutoff for a,b in rates)
        assert high+within==len(rates)
        for category,n in [("mutualism",high),("both_below_or_at_threshold",within)]:
            thresholds.append(dict(threshold_pct=cutoff,category=category,pairs=n,total=len(rates),
                percent=round(100*n/len(rates),4)))
    save("pair_growth.tsv",growth)
    save("pair_exchange.tsv",exchanges)
    save("exchange_frequencies.tsv",frequency)
    save("interaction_thresholds.tsv",thresholds)
    print(len(growth), "pairs;",len(exchanges),"direct records;",len(frequency),"compound-direction combinations")


if __name__ == "__main__":
    main()
