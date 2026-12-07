"""Check the three supplementary tables and the source numbers for Figures 1–3."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
d=Path(__file__).resolve().parent
def read(name):return pd.read_csv(d/(name+'.tsv'),sep='\t')
def check():
    models=read('genus_models');assert len(models)==6 and models.n_train.add(models.n_test).eq(3705).all()
    joint=read('agp_pair');row=joint.query("model=='base'").iloc[0]
    assert list(row[['both','target_only','candidate_only','neither']])==[39,63,274,2704]
    assert round(100*39/102,1)==38.2 and round(100*274/2978,1)==9.2
    data=read('screening_tests');g=data[data.level=='genus_species']
    valid=g.assign(ok=(g.q_pr<.05)&(g.OR>1)).groupby(['target_genus','feature','candidate']).ok.all()
    assert len(valid)==89 and valid.sum()==2
    s=data[data.level=='species_species'];assert len(s)//2==336
    raw=read('agp_joint_abundance');r=read('agp_correlations')
    assert len(raw)==39 and np.isclose(spearmanr(raw.candidate_pct,raw.target_pct).statistic,r.loc[0,'rho'])
    assert len(r)==1 and int(r.loc[0,'N'])==39 and r.loc[0,'P']<.001
    val=read('fig2D_predictions');assert len(val)==741 and val.observed.sum()==41
    assert round(roc_auc_score(val.observed,val.predicted),3)==.826
    b=read('fig2EF_features');assert len(b)==11 and dict(b.groupby('kind').size())=={'dietary':5,'microbial':6}
    focal=b[b['rank']==17].iloc[0];assert focal.label=='g__Acidaminococcus' and round(focal.gFC,2)==2.48
    m=read('macaque_abundance');li=m[m.site=='LI'];cols=['Ligilactobacillus ruminis','Acidaminococcus intestini']
    assert len(m)==66 and len(li)==28 and li[cols].gt(0).all(axis=1).sum()==28
    assert li.groupby('animal').cm.nunique().eq(7).all() and li.animal.nunique()==4
    above=li[li[cols].ge(.00005).all(axis=1)]
    assert len(above)==12 and above.animal.nunique()==4
    print('Figures 1–3 and supplement: checks passed.')
if __name__=='__main__':check()
