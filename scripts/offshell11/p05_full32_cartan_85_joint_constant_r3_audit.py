#!/usr/bin/env python3
"""Check the independently supplied bank insertion and cumulative affine solve."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import gzip
import json

from p05_full32_cartan_85_joint_low_augmentation_audit import rank

def main():
    p=ArgumentParser(description=__doc__)
    for x in ('old','prepared','bank','sealed'):
        p.add_argument(x,type=Path)
    a=p.parse_args()
    val={k:getattr(a,k).read_bytes() for k in ('old','prepared','bank','sealed')}
    old,prep,s=[json.loads(val[k]) for k in ('old','prepared','sealed')]
    assert s['original_receipt']==sha256(val['old']).hexdigest()
    assert s['prepared_target_receipt']==sha256(val['prepared']).hexdigest()
    assert s['ordered_count7_r2_bank']==sha256(val['bank']).hexdigest()
    assert s['rows'][:26]==old['rows'] and s['column_ids']==old['column_ids']==prep['column_ids']
    ids=list(map(tuple,s['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    bank=json.loads(gzip.decompress(val['bank']))['columns']
    b=[{(r,u,tuple(m)):F(x) for (r,u,m),x in c} for c in bank]
    assert len(b)==12 and len(s['rows'])==37
    for pr,st in zip(prep['prepared_rows'],s['rows'][26:]):
        assert pr['target_coordinate']==st['target_coordinate'] and pr['target']==st['target']
        a={tuple(k):F(v) for k,v in st['nonzero_left']}
        assert set(map(tuple,st['absent_by_proved_degree']))==set(map(tuple,prep['proved_zero_ids']))
        assert all(a.get(tuple(k),0)==F(v) for k,v in pr['known_left'])
        x={(r,u,tuple(m)):F(v) for (r,u,m),v in pr['missing_stencil']}
        for j,c in enumerate(b):
            assert a.get((7,2,j),0)==sum(v*c.get(k,0) for k,v in x.items())
    mat=[]
    for rr in s['rows']:
        u={tuple(k):F(v) for k,v in rr['nonzero_left']}
        mat.append([u.get(k,F(0)) for k in ids]+[F(rr['target'])])
    r,ar=rank([x[:-1] for x in mat]),rank(mat)
    z=s['linear_comparison']
    assert (r,ar)==(z['rank'],z['augmented_rank'])
    for x in z['homogeneous_kernel_sparse']:
        c=[F(0)]*125
        for k,v in x:
            c[ix[tuple(k)]]=F(v)
        assert not any(sum(a*b for a,b in zip(c,row)) for row in mat)
    assert len(z['homogeneous_kernel_sparse'])==125-r
    if z['particular'] is not None:
        c=list(map(F,z['particular']))
        assert all(sum(a*b for a,b in zip(c,row))==row[-1] for row in mat)
    elif s['gate_decided']:
        c=list(map(F,s['separator']['coefficients']))
        q=[sum(a*b[i] for a,b in zip(c,mat)) for i in range(126)]
        assert all(not a for a in q[:-1]) and q[-1]==F(s['separator']['target']) and q[-1]
    print(json.dumps(dict(schema='p05-85-constant-r3-independent-audit-v1',
        receipt=sha256(val['sealed']).hexdigest(),preserved_rows=26,verified_source_dots=132,
        rows=37,columns=125,rank=r,augmented_rank=ar,affine_direction_dimension=125-r,
        common_substitution=z['particular'] is not None,
        exact_separator=s['gate_decided']),sort_keys=True,indent=2))
if __name__=='__main__':
    main()
