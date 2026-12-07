"""Evaluate the existing SHAP ranks 1–20 with the original subject-level splits and tests."""
from pathlib import Path
import sys
import json
import hashlib
from collections import defaultdict
import io
import tarfile
from zipfile import ZipFile

from cohort import A, first, prepare, nreads, tax, args, dest, models
from stats import calculate, partial, fasta
import re
import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from statsmodels.stats.multitest import multipletests

rank = pd.concat([pd.read_csv(path, sep='\t').query('rank <= 20')
                  for path in sorted(models.glob('*_rank.tsv'))], ignore_index=True)
assert rank.groupby('target')['rank'].apply(lambda x: list(x) == list(range(1,21))).all()
assert len(rank) == 120
rank['genus'] = rank.feature.map(tax.genus)
assert rank.genus.ne(rank.target).all()
rank.to_csv(dest/'ranks.tsv', sep='\t', index=False)
prepared = {t:prepare(t) for t in rank.target.unique()}

def evaluate(z, x, sp=None):
    y,c,hold=prepared[z.target]
    rec=[]
    for part,ids in [('train',~hold),('hold',hold)]:
        jj=ids & y.gt(0) & x.gt(0)
        rho,p=partial(x[jj]/nreads[jj], y[jj]/nreads[jj], c.loc[jj]) if jj.sum()>=30 else (np.nan,np.nan)
        presence = calculate(y[ids],x[ids],c.loc[ids])
        rec.append(dict(target=z.target,feature=z.feature,rank=z.rank,species=sp,subset=part,
                        rho=rho,p_ab=p,p_pr=presence.get('p'),OR=presence.get('OR'),
                        lo=presence.get('lo'),hi=presence.get('hi'),**{k:presence[k] for k in ['n','both','candidate_only','target_only','neither']}))
    return rec

def write_results(rows,name):
    frame=pd.DataFrame(rows)
    for _,group in frame.groupby('subset'):
        for test in ['ab','pr']:
            p=group['p_'+test]
            frame.loc[p.index,'q_'+test]=np.where(p.notna(),multipletests(p.fillna(1),method='fdr_bh')[1],np.nan)
    frame.to_csv(dest/(name+'.tsv'),sep='\t',index=False)
    return frame

feature=write_results([m for z in rank.itertuples() for m in evaluate(z,A.loc[first,z.feature])],'feature_results')
biom, ann, ref = args.biom, args.taxonomy, args.reference
with ZipFile(ann) as archive:
    t=pd.read_csv(io.BytesIO(archive.read(next(n for n in archive.namelist() if n.endswith('/data/taxonomy.tsv')))),sep='\t').set_index('Feature ID')
with h5py.File(biom) as f:
    seq=f['observation/ids'].asstr()[:]
    sample=f['sample/ids'].asstr()[:]
    idx=pd.Index(sample).get_indexer(A.index)
    assert min(idx)>=0
    m=f['observation/matrix']
    mat=csr_matrix((m['data'][:],m['indices'][:],m['indptr'][:]),shape=(len(seq),len(sample)))[:,idx]
tx=t.loc[seq,'Taxon']
ss=tx.str.extract(r'(?:^|;)\s*s__([^;]+)',expand=False)
gg=tx.str.extract(r'(?:^|;)\s*g__([^;]+)',expand=False)
labels=ss.fillna(gg+' [unclassified species]')
reads=mat.sum(1).A1
rows=np.flatnonzero(labels.isin(rank.feature) & (reads>0))
records=pd.DataFrame(dict(feature=labels.iloc[rows].to_numpy(),row=rows,reads=reads[rows]))
known={}
todo=defaultdict(list)
rev=str.maketrans('ACGT','TGCA')
for row in rows:
    if row in known: continue
    q=seq[row]
    assert len(q)==100 and set(q)<=set('ACGT')
    for orient in {q,q.translate(rev)[::-1]}: todo[orient].append(row)
hits=defaultdict(set)
with tarfile.open(ref) as ar:
    buf=ar.extractfile(next(item for item in ar if item.isfile()))
    for name,dna in fasta(io.TextIOWrapper(buf,encoding='utf-8')):
        sp=name.split('s__')[1].split(' [')[0]
        for j in range(len(dna)-99):
            for row in todo.get(dna[j:j+100],()): hits[row].add(sp)
for row in rows:
    if row not in known: known[row]=' | '.join(sorted(hits[row]))
records['matches']=records.row.map(known)
records['nlabels']=records.matches.map(lambda s:len(s.split(' | ')) if s else 0)
records.to_csv(dest/'asv_matches.tsv.gz',sep='\t',index=False)
results=[]
catalog=[]
for label, sl in records.groupby('feature'):
    np.testing.assert_array_equal(mat[sl.row].sum(0).A1,A[label])
    for name,u in sl[sl.nlabels.eq(1)].groupby('matches'):
        if not re.fullmatch('[A-Z][a-z]+ [a-z]+',name) or name.split()[0]!=tax.loc[label,'genus'].split('_')[0]: continue
        x=pd.Series(mat[u.row].sum(0).A1,index=A.index).loc[first]
        frac=u.reads.sum()/sl.reads.sum()
        catalog.append(dict(feature=label,species=name,fraction=frac,n_asvs=len(u),people=sum(x>0)))
        for z in rank[rank.feature.eq(label)].itertuples():
            results.extend(evaluate(z,x,name))
species=write_results(results,'species_results')
pd.DataFrame(catalog).to_csv(dest/'catalog.tsv',sep='\t',index=False)
print('Genus–species comparisons:',len(species)//2,flush=True)
