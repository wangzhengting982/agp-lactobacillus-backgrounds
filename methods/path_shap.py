"""Exact tree-path-dependent Shapley contributions for shallow sklearn forests.
Each leaf is decomposed by integrating the derivative of its multilinear extension.
Repeated splits on a feature are grouped before integration. Bootstrap node
weights supply probabilities for unknown splits. The Gauss rule is exact for
the degree of the integrand. Values for classifiers are in probability units.
"""
import numpy as np
from functools import lru_cache

@lru_cache(maxsize=None)
def masks_and_quadrature(n):
    masks = ((np.arange(2**n)[:,None] >> np.arange(n)) & 1).astype(float)
    t, w = np.polynomial.legendre.leggauss((n+1)//2)
    return masks, (t+1)/2, w/2

def explain(model, x, probability):
    effects=np.zeros(x.shape)
    base=0.
    for est in model.estimators_:
        tr=est.tree_
        y=tr.value[:,0,-1 if probability else 0]
        if probability:y=y/tr.value[:,0,:].sum(1)
        base+=y[0]
        def visit(node,path):
            left,right=tr.children_left[node],tr.children_right[node]
            if left<0:
                if not path or y[node]==0:return
                cols=list(path); n=len(cols)
                frac=np.array([path[c][0] for c in cols])
                code=np.zeros(len(x),dtype=int)
                for bit,c in enumerate(cols):
                    _,lo,hi=path[c]
                    code+=((x[:,c]>lo)&(x[:,c]<=hi)).astype(int)<<bit
                masks,points,weights=masks_and_quadrature(n)
                vals=np.zeros((len(masks),n))
                for t,w in zip(points,weights):
                    v=frac+t*(masks-frac)
                    vals+=w*np.prod(v,axis=1)[:,None]/v
                vals*=y[node]*(masks-frac)
                effects[:,cols]+=vals[code]
                return
            c=tr.feature[node];theta=tr.threshold[node]
            den=tr.weighted_n_node_samples[node]
            for child,left_side in ((left,True),(right,False)):
                q,lo,hi=path.get(c,(1.,-np.inf,np.inf))
                item=(q*tr.weighted_n_node_samples[child]/den,lo if left_side else max(lo,theta),min(hi,theta) if left_side else hi)
                visit(child,path|{c:item})
        visit(0,{})
    base/=len(model.estimators_);effects/=len(model.estimators_)
    pred=model.predict_proba(x)[:,1] if probability else model.predict(x)
    np.testing.assert_allclose(base+effects.sum(1),pred,atol=2e-10,rtol=1e-9)
    return effects,base

