"""Functions used in the manuscript species-level screens."""
import warnings
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import rankdata, t

def partial(x,y,c):
    c=c.loc[:,c.nunique()>1]
    zz=np.column_stack([np.ones(len(c)),rankdata(c,axis=0)]) if len(c.columns) else np.ones((len(c),1))
    p=np.linalg.matrix_rank(zz)
    if len(c)<max(30,5*(p+1)):return np.nan,np.nan
    ab=rankdata(np.column_stack([x,y]),axis=0)
    res=ab-zz@np.linalg.lstsq(zz,ab,rcond=None)[0]
    if min(res.std(0))<1e-10:return np.nan,np.nan
    r=np.corrcoef(res.T)[0,1]
    df=len(c)-p-1
    return r,2*t.sf(abs(r)*np.sqrt(df/(1-r*r)),df)

def calculate(target,candidate,cov,groups=None):
    y=target.gt(0); x=candidate.gt(0); joint=x&y
    cc=[int((a&b).sum()) for a,b in [(x,y),(x,~y),(~x,y),(~x,~y)]]
    z=dict(n=len(x),both=cc[0],candidate_only=cc[1],target_only=cc[2],neither=cc[3],
           people_joint=groups[joint].nunique() if groups is not None else cc[0],
           target_pct_if_candidate_present=100*cc[0]/sum(cc[:2]) if sum(cc[:2]) else np.nan,
           target_pct_if_candidate_absent=100*cc[2]/sum(cc[2:]) if sum(cc[2:]) else np.nan)
    if min(cc)<5:
        return z|{'status':'insufficient cells'}
    cov=cov.loc[:,cov.nunique()>1].astype(float)
    design=sm.add_constant(cov.assign(candidate=x.astype(float)),has_constant='add')
    if np.linalg.matrix_rank(design)<design.shape[1]:
        return z|{'status':'rank deficient'}
    how={'cov_type':'HC0'} if groups is None else {'cov_type':'cluster','cov_kwds':{'groups':groups}}
    with warnings.catch_warnings(record=True) as ww:
        warnings.simplefilter('always')
        f=sm.GLM(y.astype(float),design,family=sm.families.Binomial()).fit(**how)
    if not f.converged or any('separation' in str(q.message).lower() for q in ww) or not np.isfinite(f.bse.candidate):
        return z|{'status':'fit unstable'}
    lo,hi=np.exp(f.conf_int().loc['candidate'])
    return z|dict(status='estimated',OR=np.exp(f.params.candidate),lo=lo,hi=hi,p=f.pvalues.candidate)

def fasta(handle):
    header = None
    pieces = []
    for line in handle:
        line = line.strip()
        if line.startswith('>'):
            if header is not None:
                yield header, ''.join(pieces).upper()
            header, pieces = line[1:], []
        else:
            pieces.append(line)
    if header is not None:
        yield header, ''.join(pieces).upper()

