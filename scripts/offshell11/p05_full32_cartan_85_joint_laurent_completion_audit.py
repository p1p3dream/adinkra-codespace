#!/usr/bin/env python3
"""Independent exact rank and affine check on the cumulative checkpoint."""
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
    assert j['column_ids']==old['column_ids'] and j['rows'][:8]==old['rows']
    ids=list(map(tuple,j['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ix)==125
    r0=a.new.with_name(j['r0_saved_basis_named_file'])
    assert sha256(r0.read_bytes()).hexdigest()==j['r0_saved_basis']
    mat=[]
    for i,row in enumerate(j['rows']):
        d={tuple(k):F(v) for k,v in row['nonzero_left']}
        zero=set(map(tuple,row['absent_by_proved_degree']))
        assert not zero&d.keys()
        if i>=8:
            assert row['target_coordinate'][:2] in ([3,1],[3,0])
            assert zero=={k for k in ids if k[0] not in (5,'pole')}
            assert row['evaluated_left_columns']==36
        mat.append([d.get(k,F(0)) for k in ids]+[F(row['target'])])
    r,s=rank([u[:-1] for u in mat]),rank(mat)
    z=j['linear_comparison']
    assert (r,s)==(z['rank'],z['augmented_rank'])
    checked=0
    if z['particular'] is not None:
        c=list(map(F,z['particular']))
        assert len(c)==125 and all(sum(a*b for a,b in zip(v,c))==v[-1] for v in mat)
        checked=len(mat)
    vectors=z['homogeneous_kernel_sparse']
    assert len(vectors)==125-r
    for g in vectors:
        h=[F(0)]*125
        for k,v in g:
            h[ix[tuple(k)]]=F(v)
        assert all(not sum(a*b for a,b in zip(v,h)) for v in mat)
    sep=j.get('separator')
    if sep:
        c=list(map(F,sep['coefficients']))
        y=[sum(z*v[i] for z,v in zip(c,mat)) for i in range(126)]
        assert not any(y[:-1]) and y[-1]==F(sep['target']) and y[-1]
    print(json.dumps(dict(schema='p05-cartan-85-joint-laurent-audit-v1',
        old_receipt=sha256(b0).hexdigest(),new_receipt=sha256(b1).hexdigest(),
        preserved_original_rows=8,checked_common_substitution_rows=checked,
        rank=r,augmented_rank=s,rows=len(mat),columns=125,
        affine_direction_dimension=len(vectors),exact_separator_checked=bool(sep),
        saved_r0_hash_checked=True,no_physical_replay=True),indent=2,sort_keys=True))
if __name__=='__main__':
    main()
