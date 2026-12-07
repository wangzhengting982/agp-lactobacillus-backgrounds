"""Refine six target genera and the top-20 candidates to pairs of species."""
from collections import defaultdict
import hashlib
import io
import json
from pathlib import Path
import re
import sys
import tarfile
from zipfile import ZipFile
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from statsmodels.stats.multitest import multipletests

from cohort import A, first, prepare, nreads, tax, args, dest as out
from stats import calculate, partial, fasta
previous=out
short=pd.read_csv(previous/'species_results.tsv',sep='\t').query("subset=='hold'")
assert len(short)==89 and not short.duplicated(['target','species']).any()
with ZipFile(args.taxonomy) as z:
    taxonomy=pd.read_csv(io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith('/data/taxonomy.tsv')))),sep='\t').set_index('Feature ID')
with h5py.File(args.biom) as f:
    seq=f['observation/ids'].asstr()[:]
    samples=f['sample/ids'].asstr()[:]
    idx=pd.Index(samples).get_indexer(A.index)
    assert min(idx)>=0
    m=f['observation/matrix']
    mat=csr_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=(len(seq),len(samples)))[:,idx]
tx=taxonomy.loc[seq,'Taxon']
annsp=tx.str.extract(r'(?:^|;)\s*s__([^;]+)',expand=False)
gen=tx.str.extract(r'(?:^|;)\s*g__([^;]+)',expand=False)
labels=annsp.fillna(gen+' [unclassified species]')
reads=mat.sum(1).A1
target_genera=set(short.target)
rows=np.flatnonzero(gen.isin(target_genera) & (reads>0))
old=pd.read_csv(previous/'asv_matches.tsv.gz',sep='\t',keep_default_na=False)
known=old.set_index('row').matches.to_dict()
lookup=defaultdict(list)
for i in rows:
    if i not in known:
        q=seq[i]
        assert set(q)<=set('ACGT') and len(q)==100
        for orient in {q,q.translate(str.maketrans('ACGT','TGCA'))[::-1]}: lookup[orient].append(i)
hits=defaultdict(set)
if lookup:
    with tarfile.open(args.reference) as ar:
        f=ar.extractfile(next(m for m in ar if m.isfile()))
        for h,dna in fasta(io.TextIOWrapper(f,encoding='utf-8')):
            sp=h.split('s__')[1].split(' [')[0]
            for j in range(len(dna)-99):
                for i in lookup.get(dna[j:j+100],()): hits[i].add(sp)
for i in rows:
    if i not in known: known[i]=' | '.join(sorted(hits[i]))
personidx=A.index.get_indexer(first)
assert min(personidx)>=0
def counts(rr):return pd.Series(mat[rr][:,personidx].sum(0).A1,index=first)
def usable(name,genus): return re.fullmatch('[A-Z][a-z]+ [a-z]+',name) is not None and name.split()[0]==genus
def concordant(i,name):
    label=annsp.iloc[i]
    if pd.isna(label):return True
    return label==name or re.search(r' sp\d+',label) is not None
target_rows=defaultdict(list)
for i in rows:
    name=known[i]
    if usable(name,gen.iloc[i]) and concordant(i,name):
        target_rows[name].append(i)
for g in target_genera:
    rr=rows[gen.iloc[rows].to_numpy()==g]
    yy,_,_=prepare(g)
    np.testing.assert_array_equal(counts(rr),yy)
target_data={sp:counts(rr) for sp,rr in target_rows.items()}
inventory=pd.DataFrame([dict(genus=s.split()[0],species=s,asvs=len(rr),persons=(target_data[s]>0).sum()) for s,rr in target_rows.items()])
inventory.sort_values(['genus','persons'],ascending=[True,False]).to_csv(out/'targets.tsv',sep='\t',index=False)
candidate_data={}
for entry in short.itertuples():
    key=(entry.feature,entry.species)
    if key not in candidate_data:
        rr=old.loc[(old.feature==entry.feature)&(old.matches==entry.species),'row'].tolist()
        assert rr
        rr=[i for i in rr if concordant(i,entry.species)]
        if rr: candidate_data[key]=counts(rr)
prepared={g:prepare(g) for g in target_genera}
def test_pairs():
    results=[]
    for z in short.itertuples():
        key=(z.feature,z.species)
        if key not in candidate_data: continue
        x=candidate_data[key]
        _,cov,hold=prepared[z.target]
        for t in inventory.loc[inventory.genus.eq(z.target),'species']:
            y=target_data[t]
            assert t.split()[0]!=z.species.split()[0]
            for part,mask in [('train',~hold),('hold',hold)]:
                jj=mask & y.gt(0) & x.gt(0)
                rho,p_ab=partial(x[jj]/nreads[jj],y[jj]/nreads[jj],cov.loc[jj]) if jj.sum()>=30 else (np.nan,np.nan)
                counts4=calculate(y[mask],x[mask],cov.loc[mask])
                results.append(dict(genus=z.target,target=t,candidate=z.species,feature=z.feature,rank=z.rank,
                                    subset=part,rho=rho,p_ab=p_ab,p_pr=counts4.get('p'),
                                    OR=counts4.get('OR'),lo=counts4.get('lo'),hi=counts4.get('hi'),
                                    **{k:counts4[k] for k in ['n','both','candidate_only','target_only','neither']}))
    tab=pd.DataFrame(results)
    assert not tab.duplicated(['subset','target','candidate']).any()
    for _,v in tab.groupby('subset'):
        for f in ['ab','pr']:
            pp=v['p_'+f]
            tab.loc[v.index,'q_'+f]=np.where(pp.notna(),multipletests(pp.fillna(1),method='fdr_bh')[1],np.nan)
    tab.to_csv(out/'agp.tsv',sep='\t',index=False)
    h=tab.query("subset=='hold'")
    print('target species', len(inventory),'represented genera',sorted(set(inventory.genus)),'pairs',len(h),'OR and abundance estimable',h.OR.notna().sum(),h.rho.notna().sum(),flush=True)
    cols=['genus','target','candidate','both','OR','lo','hi','q_pr','rho','q_ab']
    print(h[(h.q_pr<.05)|(h.q_ab<.05)][cols].round(5).to_string(index=False))

if __name__ == '__main__':
    test_pairs()
