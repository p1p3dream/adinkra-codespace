"""Exact transport of an affine equation; no reconstruction of a physical row.

Input: a closed base ledger and a descendant ledger, with ordered source IDs.
A restricted physical row q*t=r is meaningful on x=x0+Z*t only. Return the
restriction on the descendant parameter space, proving containment by row prefix.
"""
from fractions import Fraction as F

def read_basis(ledger):
    ids=[tuple(v) for v in ledger['column_ids']]; ix={k:i for i,k in enumerate(ids)}
    assert len(ix)==len(ids)
    c=ledger['linear_comparison']; x=list(map(F,c['particular']))
    z=[[F(0)]*len(ids) for _ in c['homogeneous_kernel_sparse']]
    for i,s in enumerate(c['homogeneous_kernel_sparse']):
        for k,v in s:z[i][ix[tuple(k)]]=F(v)
    free=ledger['free_columns']
    assert len(free)==len(z) and len(set(free))==len(free) and len(x)==len(ids)
    assert all(v[j]==(u==i) for i,v in enumerate(z) for u,j in enumerate(free))
    return x,z,free

def transport(parent,child,q,r):
    assert parent['column_ids']==child['column_ids'] and child['rows'][:len(parent['rows'])]==parent['rows']
    assert all(parent[k]==child[k] for k in ('roots','full_original_domain','source_order_binding','pair_chart_receipt'))
    x,z,free=read_basis(parent);y,w,_=read_basis(child);q=list(map(F,q));r=F(r);assert len(q)==len(free)
    # Recheck the affine embedding, not just a shared list of equations.
    shift=[y[j]-x[j] for j in free]
    assert all(x[k]+sum(a*v[k] for a,v in zip(shift,z) if a and v[k])==y[k] for k in range(len(y)))
    for u in w:
        assert all(sum(u[j]*v[k] for j,v in zip(free,z) if u[j] and v[k])==u[k] for k in range(len(y)))
    qnew=[sum(a*u[j] for a,j in zip(q,free)) for u in w]
    rnew=r-sum(a*b for a,b in zip(q,shift))
    return qnew,rnew
