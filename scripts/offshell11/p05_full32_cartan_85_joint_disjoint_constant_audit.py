#!/usr/bin/env python3
"""Audit all eight previously evaluated rows without any physical read."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import json

from p05_full32_cartan_85_joint_low_augmentation_audit import rank

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('old',type=Path)
    p.add_argument('new',type=Path)
    a=p.parse_args()
    b0,b1=a.old.read_bytes(),a.new.read_bytes()
    old,j=json.loads(b0),json.loads(b1)
    assert j['original_receipt']==sha256(b0).hexdigest()
    assert j['column_ids']==old['column_ids'] and j['rows'][:6]==old['rows']
    assert len(j['rows'])==8
    ids=list(map(tuple,j['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ix)==125
    mat=[]
    for k,r in enumerate(j['rows']):
        q={tuple(a):F(c) for a,c in r['nonzero_left']}
        z=set(map(tuple,r['absent_by_proved_degree']))
        assert len(z)==100 and len(q)<=25 and not z&q.keys()
        assert r['evaluated_left_columns']==25
        if k>=6:
            assert r['target_coordinate'][:2]==[5,4]
            assert z=={u for u in ids if u[0]!='pole' and not (u[0]==5 and u[1] in (1,2))}
        mat.append([q.get(k,F(0)) for k in ids]+[F(r['target'])])
    r,s=rank([v[:-1] for v in mat]),rank(mat)
    assert r==s==7
    z=j['linear_comparison']
    assert z['rank']==r and z['augmented_rank']==s
    c=list(map(F,z['particular']))
    assert len(c)==125
    assert all(sum(a*b for a,b in zip(v,c))==v[-1] for v in mat)
    assert len(z['homogeneous_kernel_sparse'])==118
    for g in z['homogeneous_kernel_sparse']:
        h=[F(0)]*125
        for k,v in g:
            h[ix[tuple(k)]]=F(v)
        assert all(not sum(a*b for a,b in zip(v,h)) for v in mat)
    print(json.dumps(dict(schema='p05-cartan-85-disjoint-constant-audit-v1',
                old_receipt=sha256(b0).hexdigest(),new_receipt=sha256(b1).hexdigest(),
                preserved_original_rows=6,checked_common_substitution_rows=8,
                exact_rank=r,exact_augmented_rank=s,verified_affine_direction_dimension=118,
                multiplied_no_physical_cochain=True,no_85_membership_claim=True),indent=2,sort_keys=True))
if __name__=='__main__':
    main()
