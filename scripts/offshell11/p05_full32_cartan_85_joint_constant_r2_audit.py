#!/usr/bin/env python3
"""Independent exact audit of the cumulative constant r2 checkpoint."""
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
    assert j['rows'][:37]==old['rows'] and j['column_ids']==old['column_ids']
    ids=list(map(tuple,j['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ix)==125
    Z=set(map(tuple,j['proved_zero_ids']))
    assert len(Z)==49
    assert Z=={k for k in ids if k[0]!='pole' and k[0]!=5 and not (k[0]==7 and k[1] in (1,2))}
    mat=[]
    for i,row in enumerate(j['rows']):
        x={tuple(k):F(v) for k,v in row['nonzero_left']}
        if i>=37:
            assert row['target_coordinate'][:2]==[5,2]
            assert set(map(tuple,row['absent_by_proved_degree']))==Z
            assert row['evaluated_left_columns']==76 and not Z&x.keys()
        mat.append([x.get(k,F(0)) for k in ids]+[F(row['target'])])
    R,A=rank([v[:-1] for v in mat]),rank(mat)
    h=j['linear_comparison']
    assert (R,A)==(h['rank'],h['augmented_rank'])
    if h['particular'] is not None:
        q=list(map(F,h['particular']))
        assert len(q)==125 and all(sum(x*y for x,y in zip(q,w))==w[-1] for w in mat)
    vv=h['homogeneous_kernel_sparse']
    assert len(vv)==125-R
    for v in vv:
        q=[F(0)]*125
        for k,y in v:
            q[ix[tuple(k)]]=F(y)
        assert not any(sum(x*y for x,y in zip(q,w)) for w in mat)
    if j['gate_decided']:
        q=list(map(F,j['separator']['coefficients']))
        d=[sum(x*w[i] for x,w in zip(q,mat)) for i in range(126)]
        assert not any(d[:-1]) and d[-1]==F(j['separator']['target']) and d[-1]
    for x in j['source_basis_checkpoints'].values():
        assert sha256(a.new.with_name(x['file']).read_bytes()).hexdigest()==x['sha256']
    print(json.dumps(dict(schema='p05-cartan-85-constant-r2-independent-audit-v1',
         receipt=sha256(b1).hexdigest(),preserved_original_rows=37,rows=len(mat),rank=R,
         augmented_rank=A,affine_directions=125-R,exact_separator=j['gate_decided'],
         common_substitution=h['particular'] is not None,source_basis_hashes_checked=len(j['source_basis_checkpoints']),
         no_physical_replay=True),sort_keys=True,indent=2))
if __name__=='__main__':
    main()
