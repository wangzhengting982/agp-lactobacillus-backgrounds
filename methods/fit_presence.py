"""Presence ranking for each target using subject-grouped holdout and tuning folds."""
from pathlib import Path
import os,sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import numpy as np,pandas as pd
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import RandomForestClassifier
from concurrent.futures import ThreadPoolExecutor

inputs,out,shap_source=map(Path,sys.argv[1:4])
mode=sys.argv[4]
split_seed=int(sys.argv[5]) if len(sys.argv)>5 else 20261123
sys.path.insert(0,str(shap_source))
from path_shap import explain
assert mode in ('sample','person')
out=out/mode;out.mkdir(parents=True,exist_ok=True)
A=pd.read_pickle(inputs/'microbes.pkl');diet=pd.read_pickle(inputs/'diet.pkl');base=pd.read_pickle(inputs/'base.pkl')
tax=pd.read_csv(inputs/'taxonomy.tsv',sep='\t').set_index('feature')
g=pd.read_csv(inputs/'groups.tsv',sep='\t',dtype=str).set_index('sample_id').subject
assert A.index.equals(g.index) and diet.index.equals(g.index) and base.index.equals(g.index)
G=g.to_numpy();old_seed=20261123
tot=A.sum(axis=1).to_numpy()
weights=1/g.map(g.value_counts()).to_numpy() if mode=='person' else np.ones(len(g))
targets=['Lacticaseibacillus','Lactobacillus','Leuconostoc','Limosilactobacillus','Ligilactobacillus','Streptococcus']
def run(tg):
    use=tax.genus.ne(tg)
    own=A.loc[:,~use].sum(axis=1).to_numpy()
    y=own>0
    names=tax.index[use]
    rem=tot-own;assert np.all(rem>0)
    prop=A[names].to_numpy(dtype=np.float32)/rem.astype(np.float32)[:,None]
    div=-(prop*np.log(np.maximum(prop,1e-30))).sum(axis=1)
    # Dissimilarity always uses an inner-training-only reference profile.
    nonmicro=np.column_stack([base,np.log1p(rem),div,np.zeros(len(g)),diet]).astype('float32')
    bc=base.shape[1]+2
    X=np.column_stack([nonmicro,np.log1p(prop*1e6)]).astype('float32')
    missing=np.flatnonzero(~np.isfinite(nonmicro).all(0))
    def split(a,k):
        cv=StratifiedGroupKFold(n_splits=k,shuffle=True,random_state=split_seed)
        return [(a[i],a[j]) for i,j in cv.split(a,y[a],G[a])]
    outer=split(np.arange(len(y)),5)
    def discrepancy(pair):
        idx=pair[1]
        return abs(len(idx)/len(y)-.2)+abs(y[idx].mean()-y.mean())
    train,test=min(outer,key=discrepancy);inner=split(train,3)
    def make_pair(a,b):
        assert not set(G[a])&set(G[b])
        aa,bb=X[a],X[b]
        if mode=='sample':cen=prop[a].mean(axis=0,dtype=np.float64).astype('float32')
        else:cen=np.average(prop[a],axis=0,weights=weights[a]).astype('float32')
        aa[:,bc]=.5*np.abs(prop[a]-cen).sum(axis=1)
        bb[:,bc]=.5*np.abs(prop[b]-cen).sum(axis=1)
        for c in missing:
            med=np.nanmedian(aa[:,c]);assert np.isfinite(med)
            aa[:,c]=np.where(np.isfinite(aa[:,c]),aa[:,c],med)
            bb[:,c]=np.where(np.isfinite(bb[:,c]),bb[:,c],med)
        return aa,bb
    def build(depth,a,x):
        model=RandomForestClassifier(n_estimators=96,min_samples_leaf=5,max_features='sqrt',max_depth=depth,random_state=old_seed,n_jobs=1)
        return model.fit(x,y[a],sample_weight=weights[a] if mode=='person' else None)
    scores={4:[],6:[]}
    for a,b in inner:
        xx,vv=make_pair(a,b)
        for depth in scores:
            m=build(depth,a,xx)
            scores[depth].append(roc_auc_score(y[b],m.predict_proba(vv)[:,1],sample_weight=weights[b]))
        del xx,vv
    best=max(scores,key=lambda d:np.mean(scores[d]))
    xx,vv=make_pair(train,test);m=build(best,train,xx)
    predicted=m.predict_proba(vv)[:,1];rng=np.random.default_rng(old_seed)
    if mode=='sample':which=np.sort(rng.choice(len(train),256,replace=False))
    else:
        people=G[train];which=np.array([rng.choice(np.flatnonzero(people==pid)) for pid in rng.choice(np.unique(people),256,replace=False)])
    phi,bias=explain(m,xx[which],True);imp=np.abs(phi[:,nonmicro.shape[1]:]).mean(axis=0)
    diet_effects=np.abs(phi[:,nonmicro.shape[1]-diet.shape[1]:nonmicro.shape[1]]).mean(axis=0)
    diet_rows=pd.DataFrame({'target':tg,'diet_variable':diet.columns,'mean_abs_SHAP':diet_effects})
    diet_rows['diet_rank']=diet_rows.mean_abs_SHAP.rank(ascending=False,method='min').astype(int)
    diet_rows.sort_values(['diet_rank','diet_variable']).to_csv(out/(tg+'_diet.tsv'),sep='\t',index=False)
    rank=pd.DataFrame({'target':tg,'feature':names,'mean_abs_SHAP':imp})
    rank['rank']=rank.mean_abs_SHAP.rank(ascending=False,method='min').astype(int)
    rank=rank.sort_values(['rank','feature'])
    # Break exact SHAP ties deterministically in feature-name order.
    rank['rank']=np.arange(1,len(rank)+1)
    rank.to_csv(out/(tg+'_rank.tsv'),sep='\t',index=False)
    pd.DataFrame({'sample_id':g.index[test],'subject':G[test],'observed':y[test].astype(int),'predicted':predicted}).to_csv(out/(tg+'_validation.tsv'),sep='\t',index=False)
    a,p=np.unique(G[test],return_counts=True)
    result=dict(target=tg,n_train=len(train),n_test=len(test),persons_train=len(set(G[train])),persons_test=len(a),target_present=int(y.sum()),test_events=int(y[test].sum()),max_depth=best,cv_depth4=np.mean(scores[4]),cv_depth6=np.mean(scores[6]),AUROC=roc_auc_score(y[test],predicted,sample_weight=weights[test]))
    print(mode,tg,rank.iloc[0].feature,flush=True)
    return result
with ThreadPoolExecutor(max_workers=3) as pool:summary=list(pool.map(run,targets))
pd.DataFrame(summary).to_csv(out/'models.tsv',sep='\t',index=False)


pd.concat(pd.read_csv(out/(tg+'_diet.tsv'),sep='\t') for tg in targets).to_csv(out/'diet_presence_ranks.tsv',sep='\t',index=False)
