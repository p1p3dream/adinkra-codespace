#!/usr/bin/env python3
"""Boundedly reconstruct the degree-23 dual normalization obstruction."""
import argparse
import json
from pathlib import Path

from reconstruct_frozen_Maxwell_176_pivots import residues
from reconstruct_frozen_Maxwell_degree31 import evaluate, gaussian_solve, independent, modvec, numbers
from transport_frozen_Maxwell_receivers import digest


def load(path):
    return json.loads(path.read_text())


def row_set(work,capfile,exportfile):
    C=load(capfile); E=load(exportfile)
    A,h=residues(work,C,E)
    T={(k,j):list(zip(A[k][0][i],A[k][1][i],strict=True))
       for k,v in E.items() for i,j in enumerate(v)}
    return T,h


def run(d25,d23,upper,out):
    a=d25/'joined-ranks.json'; b=d23/'joined-ranks23.json'
    x,y=load(a),load(b)
    assert y['constraint_rank']==y['augmented_rank']==102
    p=x['actual_constraint_pivot_rows']
    q=y['actual_constraint_pivot_rows']
    assert len(p)==87 and len(q)==102 and q[:87]==p
    U=load(upper)
    T,H=row_set(d25/'exact-pivots-CRT',d25/'capacity.json',d25/'pivot-export.json')
    J,K=row_set(d23/'exact-pivots23',d23/'capacity23.json',d23/'pivot-export23.json')
    assert not (T.keys()&J.keys()) and set(J)==set(map(tuple,q[87:]))
    U0={('upper',j):[(int(r),int(i)) for r,i in v]+[(0,0)]*105 for j,v in enumerate(U['rows'])}
    M={**U0,**T,**J}
    vec=[M[tuple(v)] for v in q]
    norm=M['A3',0]
    rr,cols=independent(map(modvec,vec))
    assert rr==list(range(102)) and len(cols)==102
    F=[[row[j] for row in vec] for j in cols]
    z=gaussian_solve(F,[norm[j] for j in cols])
    t=dict(enumerate(z))
    residual=[j for j in range(176) if evaluate([row[j] for row in vec],t)!=norm[j]]
    R=dict(schema='11d-frozen-Maxwell-176-D23-dual-characteristic-zero-v1',
           normalization_row_in_constraint_span=not residual,
           verified_source_columns=176-len(residual),residual_columns=residual,
           independent_rows=q,coefficients=numbers(t),pivot_columns=cols,
           inputs=dict(prior_rank=digest(a),next_rank=digest(b),upper=digest(upper),
                       prior_capacity=digest(d25/'capacity.json'),next_capacity=digest(d23/'capacity23.json'),
                       pivot_device_D25=H,pivot_device_D23=K),
           scope='Cubic 176-source cutoff only. Exact obstruction proves no normalized solution satisfying the recorded selected rows.')
    out.write_text(json.dumps(R,indent=2,sort_keys=True)+'\n')
    assert not residual,('finite-field span did not lift',residual)
    print('exact dual obstruction: 176 of 176 columns and',sum(bool(a or b) for a,b in z),'nonzero multipliers',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('d25','d23','upper','out'):
        p.add_argument(a,type=Path)
    a=p.parse_args()
    run(a.d25,a.d23,a.upper,a.out)
