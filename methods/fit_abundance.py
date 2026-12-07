"""Use the frozen 3,705-sample presence holdouts to model nonzero genus abundance."""
import os
import sys
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error, r2_score
from sklearn.model_selection import GroupKFold

here = Path(__file__).resolve().parent
inputs, original, out = map(Path, sys.argv[1:4])
sys.path.insert(0,str(here))
from path_shap import explain

seed = 20261123
counts, diet, base = [pd.read_pickle(inputs / (key + ".pkl"))
                      for key in ("microbes", "diet", "base")]
tax = pd.read_csv(inputs / "taxonomy.tsv", sep="\t").set_index("feature")
groups = pd.read_csv(inputs / "groups.tsv", sep="\t", dtype=str).set_index("sample_id").subject
assert len(counts) == 3705 and groups.nunique() == 3080 and diet.shape[1] == 406
assert counts.index.equals(groups.index) and counts.index.equals(diet.index) and counts.index.equals(base.index)
assert list(tax.index) == list(counts.columns)

models = pd.read_csv(original / "models.tsv", sep="\t").set_index("target")
diet1 = pd.read_csv(original / "diet_presence_ranks.tsv", sep="\t")
total = counts.sum(axis=1).to_numpy()

out.mkdir(exist_ok=True)

def fit_target(target):
    test_log = pd.read_csv(original / f"{target}_validation.tsv", sep="\t", dtype={"sample_id":str})
    in_test = counts.index.isin(test_log.sample_id)
    features = tax.index[tax.genus != target]
    own = counts.loc[:, tax.genus == target].sum(axis=1).to_numpy()
    positive = own > 0
    train = np.flatnonzero(positive & ~in_test)
    test = np.flatnonzero(positive & in_test)
    assert len(test) == models.loc[target, "test_events"]
    assert len(test) + len(train) == models.loc[target, "target_present"]
    assert not set(groups[~in_test]) & set(groups[in_test])
    assert np.array_equal(test_log.observed.to_numpy(), positive[counts.index.get_indexer(test_log.sample_id)])
    rem = total - own
    abundance = own / total
    y = np.full(len(counts), np.nan)
    y[positive] = np.log10(abundance[positive])
    prop = counts[features].to_numpy(dtype=np.float32) / rem.astype(np.float32)[:, None]
    diversity = -(prop * np.log(np.maximum(prop, 1e-30))).sum(axis=1)
    nuisance = np.column_stack([base, np.log1p(rem), diversity, np.zeros(len(rem))])
    n_nuisance = nuisance.shape[1]
    raw = np.column_stack([nuisance, diet, np.log1p(1e6 * prop)]).astype(np.float32)
    missing = np.flatnonzero(~np.isfinite(raw).all(axis=0))

    def matrices(a, b):
        assert not set(groups.iloc[a]) & set(groups.iloc[b])
        xx, vv = raw[a], raw[b]
        center = prop[a].mean(axis=0, dtype=np.float64).astype(np.float32)
        for arr, idx in [(xx,a), (vv,b)]:
            arr[:, n_nuisance-1] = 0.5 * np.abs(prop[idx] - center).sum(axis=1)
        for c in missing:
            valid = xx[np.isfinite(xx[:,c]), c]
            med = np.median(valid) if valid.size else 0.0
            xx[:,c] = np.where(np.isfinite(xx[:,c]), xx[:,c], med)
            vv[:,c] = np.where(np.isfinite(vv[:,c]), vv[:,c], med)
        return xx, vv

    def forest(depth):
        return RandomForestRegressor(n_estimators=96, max_depth=depth,
                                     min_samples_leaf=5, max_features="sqrt",
                                     random_state=seed, n_jobs=3)

    scores = {4:[], 6:[]}
    for a0,b0 in GroupKFold(n_splits=3, shuffle=True, random_state=seed).split(train, groups=groups.iloc[train]):
        a, b = train[a0], train[b0]
        xx, vv = matrices(a,b)
        for depth in scores:
            pred = forest(depth).fit(xx,y[a]).predict(vv)
            scores[depth].append(mean_squared_error(y[b], pred))
    depth = min(scores, key=lambda x: np.mean(scores[x]))
    xx,vv = matrices(train,test)
    model = forest(depth).fit(xx, y[train])
    yp = model.predict(vv)
    rng = np.random.default_rng(seed)
    ix = np.sort(rng.choice(len(train), min(256,len(train)), replace=False))
    importance = np.abs(explain(model,xx[ix],False)[0]).mean(axis=0)
    presence = pd.read_csv(original / f"{target}_rank.tsv", sep="\t")
    d = diet1[diet1.target == target].rename(columns={"diet_variable":"feature", "diet_rank":"rank"})
    pi = pd.concat([presence.assign(kind="microbe"),d.assign(kind="diet")])
    rows = []
    for kind,names,im in [("microbe", features,importance[n_nuisance+diet.shape[1]:]),
                          ("diet",diet.columns,importance[n_nuisance:n_nuisance+diet.shape[1]])]:
        z = pd.DataFrame({"feature":names,"abundance_SHAP":im})
        z["abundance_rank"] = z.abundance_SHAP.rank(ascending=False,method="min").astype(int)
        z = z.merge(pi[pi.kind==kind][["feature","rank","mean_abs_SHAP"]],on="feature",validate="one_to_one").rename(
            columns={"rank":"presence_rank","mean_abs_SHAP":"presence_SHAP"})
        assert len(z)==len(names) and (z.abundance_rank<=10).sum()==10 and (z.presence_rank<=10).sum()==10
        rows.append(z.assign(kind=kind,target=target))
    pd.DataFrame({"sample_id":counts.index[test],"observed_log10":y[test],"predicted_log10":yp}).to_csv(out/f"{target}_pred.tsv",sep="\t",index=False)
    ranked = pd.concat(rows)
    ranked.to_csv(out/f"{target}_both.tsv",sep="\t",index=False)
    return dict(target=target,train_positive=len(train),test_positive=len(test),
                train_positive_people=groups.iloc[train].nunique(),test_positive_people=groups.iloc[test].nunique(),
                AUROC=models.loc[target,"AUROC"],depth=depth,R2=r2_score(y[test],yp),
                MAE=mean_absolute_error(y[test],yp),RMSE=mean_squared_error(y[test],yp)**0.5,
                mean_train_baseline_MAE=mean_absolute_error(y[test],np.full(len(test),y[train].mean())),
                CV_MSE_depth4=np.mean(scores[4]),CV_MSE_depth6=np.mean(scores[6]))

if __name__ == "__main__":
    records = []
    for target in models.index:
        row = fit_target(target)
        records.append(row)
        print(row,flush=True)
    pd.DataFrame(records).to_csv(out/"performance.tsv",sep="\t",index=False)
