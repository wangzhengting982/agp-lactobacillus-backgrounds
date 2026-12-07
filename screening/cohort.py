"""Load subject-level covariates and the original genus-specific test assignments."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
p = argparse.ArgumentParser()
for name in ("inputs", "models", "biom", "taxonomy", "reference", "output"):
    p.add_argument(name, type=Path)
args = p.parse_args()
inputs, models, dest = args.inputs, args.models, args.output
dest.mkdir(parents=True, exist_ok=True)

A = pd.read_pickle(inputs / "microbes.pkl")
b = pd.read_pickle(inputs / "base.pkl")
tax = pd.read_csv(inputs / "taxonomy.tsv", sep="\t").set_index("feature")
g = pd.read_csv(inputs / "groups.tsv", sep="\t", dtype=str).set_index("sample_id").subject
assert A.index.equals(g.index) and A.index.equals(b.index) and tax.index.equals(A.columns)
first = g.sort_index().drop_duplicates().index
assert len(first) == 3080 and len(A) == 3705
nreads = A.sum(axis=1).loc[first]
cv = b.loc[first, ["age", "bmi", "sex_male"]].copy()
for col in list(cv):
    cv[col + "_missing"] = cv[col].isna().astype(int)
    cv[col] = cv[col].fillna(cv[col].median())

def prepare(tg):
    yy = A.loc[first, tax.genus.eq(tg)].sum(axis=1)
    c = cv.assign(non_target_depth=np.log1p(nreads - yy))
    test = pd.read_csv(models / (tg + "_validation.tsv"), sep="\t", dtype=str)
    hold = g.loc[first].isin(test.subject)
    assert set(g.loc[first[hold]]) == set(test.subject)
    return yy, c, hold

