#!/usr/bin/env python3
"""Exact parabolic upper bounds for the three literal metric target spaces."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

from run_frozen_Maxwell_complete_packet import J,sha
from seal_frozen_Maxwell_B5_frame import dump
from sparse_exact_kernel import sparse_eliminate
from stage_frozen_Maxwell_B5_endpoint import POS,SIM,root_matrices
from stage_frozen_Maxwell_next_recoupled import mask_actions


def sym_action(vec,chart):
    find={k:j for j,k in enumerate(chart)}
    ans=[]
    for a,b in chart:
        col=defaultdict(Q)
        pairs=((a,b),) if a==b else ((a,b),(b,a))
        for u,v in pairs:
            for j,c in vec[u].items():
                if (j,v) in find:col[find[(j,v)]]+=c
            for j,c in vec[v].items():
                if (u,j) in find:col[find[(u,j)]]+=c
        ans.append({j:t for j,t in col.items() if t})
    return ans


def certify(rows,n):
    rank,free,C=sparse_eliminate(rows,n)
    assert rank+len(free)==n
    assert all(all(sum(z*C[j].get(u,0) for j,z in R.items())==0 for u in free) for R in rows)
    return len(free),rank,len(rows)*len(free)


def run(fixture,weights,out):
    T=J(weights/'metric-weights.json')
    f=weights/'metric-coordinates.npz'
    assert T['operands_sha256']==sha(f) and T['fixture_sha256']==sha(fixture)
    Z=np.load(f); F,R=root_matrices(J(fixture))
    V=F[4]
    G=V.T@(np.array([-1]+[1]*10)[:,None]*V)
    assert not G.imag.any() and np.array_equal(G.real,G.real.round())
    G=G.real.astype(np.int64)
    chart=[tuple(map(int,x)) for x in Z['chart']]
    assert len(chart)==55 and all(8 not in x for x in chart)
    actions=[]
    for i,a in enumerate(SIM):
        A=tuple(a[j] for j in (3,1,2,0,4))
        if i==0:A=tuple(-x for x in A)
        if A in POS:
            S,X,_=R[POS.index(A)][0]
        else:
            S,X,_=R[POS.index(tuple(-a for a in A))][1]
        assert not X[8]
        actions.append((S,sym_action(X,chart)))
    trace=[int(G[i,j])*(1 if i==j else 2) for i,j in chart]
    out.mkdir(parents=True,exist_ok=True)
    all_sectors=[]
    for item in T['sectors']:
        sector=item['sector']; coords=Z[sector]
        grade=np.bitwise_count(coords[:,0])
        subsets=[]
        for d in sorted(set(grade.tolist())):
            X=coords[grade==d]; n=len(X); bodies=[]; counts=[]
            for S,V in actions:
                rows=defaultdict(dict)
                for j,(m,h) in enumerate(X):
                    m,h=int(m),int(h)
                    for a,c in mask_actions(m,S):
                        rows[a,h][j]=c
                    for a,c in V[h].items():
                        rows[m,a][j]=c
                bodies.extend(rows[u] for u in sorted(rows))
                counts.append(len(rows))
            Tr=defaultdict(dict)
            for k,(m,h) in enumerate(X):
                x=trace[int(h)]
                if x: Tr[int(m)][k]=Q(x)
            n0,r,c0=certify(bodies,n)
            n1,r1,c1=certify(bodies+list(Tr.values()),n)
            subsets.append(dict(grade=d,coordinate_columns=n,rows_per_root=counts,
                  exact_parabolic_rank=r,metric_quotient_dimension=n0,
                  trace_rows=len(Tr),tracefree_parabolic_rank=r1,tracefree_metric_quotient_dimension=n1,
                  exact_substitutions=c0+c1))
            print(sector,d,n,n0,n1,flush=True)
        all_sectors.append(dict(sector=sector,all_coordinates=len(coords),grades=subsets,
                 total_metric_quotient_dimension=sum(v['metric_quotient_dimension'] for v in subsets),
                 total_tracefree_dimension=sum(v['tracefree_metric_quotient_dimension'] for v in subsets)))
    dump(out/'metric-quotient-exact-upper-bounds.json',dict(
        schema='11d-frozen-ordinary-metric-parabolic-upper-bounds-v1',sectors=all_sectors,
        quotiented_vector='v4_minus',root_chart='first plane transposed with fourth',
        necessary_for_covariant_targets=True,verified_exact_over='Q',
        fixture_sha256=sha(fixture),weight_receipt_sha256=sha(weights/'metric-weights.json')))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','weights','out'):p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
