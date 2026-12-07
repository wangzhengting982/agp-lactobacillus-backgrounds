"""Recreate the figure source tables from the original genus analysis.
Usage: python prepare_figure2.py INPUT_MATRICES MODEL_RESULTS DIET_RANKS_TSV OUTPUT
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
GENUS='Ligilactobacillus'
def export(df,p):df.to_csv(p,sep='\t',index=False,float_format='%.15g')
def build(inputs,models,diet_rank,out):
    out.mkdir(exist_ok=True,parents=True)
    a=pd.read_pickle(inputs/'microbes.pkl'); d=pd.read_pickle(inputs/'diet.pkl')
    groups=pd.read_csv(inputs/'groups.tsv',sep='\t',dtype=str).set_index('sample_id').subject
    tax=pd.read_csv(inputs/'taxonomy.tsv',sep='\t').set_index('feature')
    val=pd.read_csv(models/(GENUS+'_validation.tsv'),sep='\t',dtype={'sample_id':str}).set_index('sample_id')
    sel=tax.index[tax.genus.ne(GENUS)]
    m=a[sel].div(a[sel].sum(1),axis=0)*1e6
    y=a.loc[:,tax.genus.eq(GENUS)].sum(1)>0
    test=a.index.isin(val.index);train=~test
    assert not set(groups[train]) & set(groups[test])
    assert np.array_equal(y.loc[val.index].to_numpy(),val.observed.to_numpy())
    assert (sum(train),sum(test),y[train].sum(),(~y[train]).sum(),y[test].sum())==(2964,741,140,2824,41)
    assert round(roc_auc_score(val.observed,val.predicted),3)==.826
    export(val[['observed','predicted']].reset_index(drop=True),out/'fig2D_predictions.tsv')
    mr=pd.read_csv(models/(GENUS+'_rank.tsv'),sep='\t').sort_values('rank')
    dr=pd.read_csv(diet_rank,sep='\t').query('target==@GENUS').sort_values('diet_rank')
    rows=[];matrix={}
    for kind,frame,items in [('microbial',m,[(r['feature'],r['rank'],r['mean_abs_SHAP']) for _,r in mr.head(17).iterrows() if r['rank']<=5 or r['rank']==17]),('dietary',d,[(r.diet_variable,r.diet_rank,r.mean_abs_SHAP) for r in dr.head(5).itertuples()])]:
        fields=[x[0] for x in items]
        for feat,rank,shap in items:
            raw=frame[feat];v=np.log2(1+raw)
            if kind=='microbial':
                label=('g__'+feat.split(' [')[0] if ' [unclassified species]' in feat else 's__'+feat);unit='reads per million non-target reads'
            else:
                label=feat.split('::')[1];unit='oz eq/day' if feat.startswith('equivalent::') else 'g/day'
            row=dict(kind=kind,rank=int(rank),source_feature=feat,label=label,unit=unit,mean_abs_SHAP=shap)
            quant=[]
            for key,pres in [('absence',False),('presence',True)]:
                u=v[train & y.eq(pres)].dropna().to_numpy()
                q=np.quantile(u,[.25,.5,.75]);delta=1.5*(q[2]-q[0])
                vals=[u[u>=q[0]-delta].min(),*q,u[u<=q[2]+delta].max()]
                row.update({key+'_'+s:float(t) for s,t in zip(['low','q1','median','q3','high'],vals)})
                row[key+'_observed']=len(u);row[key+'_nonzero']=int((u>0).sum())
                quant.append(np.quantile(u,np.arange(1,10)/10))
            row['gFC']=np.mean(quant[1]-quant[0]);rows.append(row)
        matrix[kind]=(frame,fields[:4])
    tab=pd.DataFrame(rows);export(tab,out/'fig2EF_features.tsv')
    assert round(tab.loc[tab['rank'].eq(17),'gFC'].iloc[0],2)==2.48
    matrixrows=[]
    for subset,mask in [('train',train),('test',test)]:
        # Two observed positives and two negatives, first by sample identifier within each stratum.
        ids=[v for pair in zip(*[sorted(a.index[mask & y.eq(i)])[:2] for i in (False,True)]) for v in pair]
        for i,k in enumerate(ids):
            for kind,(frame,fields) in matrix.items():
                for j,feat in enumerate(fields):
                    ref=np.sort(frame.loc[train,feat].dropna());obs=frame.at[k,feat]
                    if not np.isfinite(obs):obs=np.median(ref)
                    frac=(np.searchsorted(ref,obs,'left')+np.searchsorted(ref,obs,'right'))/(2*len(ref))
                    matrixrows.append([subset,i+1,kind,j+1,feat,frac,int(y.at[k])])
    export(pd.DataFrame(matrixrows,columns=['split','row','kind','column','source_feature','training_percentile','outcome']),out/'fig2AB_examples.tsv')
    pd.DataFrame([dict(target=GENUS,n_train=int(train.sum()),n_test=int(test.sum()),n_diet=len(d.columns),n_micro=len(m.columns),auroc=roc_auc_score(val.observed,val.predicted))]).to_csv(out/'fig2_model.tsv',sep='\t',index=False)
if __name__=='__main__':build(*map(Path,sys.argv[1:5]))
