"""Compute the adjusted focal-pair estimates and the joint abundance coordinates."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from screen_species import candidate_data, target_data
from cohort import A, first, nreads as depth, prepare as get, dest as out, inputs
from stats import calculate
t='Ligilactobacillus ruminis'; a='Acidaminococcus intestini'
x=candidate_data[('Acidaminococcus [unclassified species]',a)];y=target_data[t]
gg,cov,hold=get('Ligilactobacillus')
diet=pd.read_pickle(inputs/'diet.pkl').loc[first]
base=pd.read_pickle(inputs/'base.pkl').loc[first]
factors=pd.DataFrame({'yogurt':np.log1p(diet['equivalent::MPED__Number_of_yogurt_cup_equivalents_in_cup_eq']),'fiber':np.log1p(diet['nutrient::Total_Dietary_Fiber_in_g']),'energy':base.energy})
ok=np.isfinite(factors).all(axis=1)
rec=[]
for sub,sl in [('all',ok),('train',ok&~hold),('hold',ok&hold)]:
    for nm,cc in [('base',cov),('food',cov.join(factors))]:
        rec.append(dict(subset=sub,model=nm)|calculate(y[sl],x[sl],cc.loc[sl]))
df=pd.DataFrame(rec)
df.to_csv(out/'diet.tsv',sep='\t',index=False)
v=df.query("subset=='hold' and model=='base'").iloc[0]
assert np.isclose(v.OR,8.640637,rtol=1e-5) and v.both==15
pair = pd.DataFrame({"candidate_pct": x / depth * 100, "target_pct": y / depth * 100})
joint = pair.loc[(x > 0) & (y > 0)]
joint.to_csv(out/"agp_joint_abundance.tsv", sep="\t", index=False)
rho, p = spearmanr(joint.candidate_pct, joint.target_pct)
pd.DataFrame([{"N": len(joint), "rho": rho, "P": p}]).to_csv(out/"agp_correlations.tsv", sep="\t", index=False)
df.loc[df.subset.eq("all"), ["model","n","both","candidate_only","target_only","neither","OR","lo","hi"]].to_csv(out/"agp_pair.tsv",sep="\t",index=False)
