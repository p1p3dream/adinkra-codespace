#!/usr/bin/env python3
"""Audit the affine Casimir pencil without rebuilding any physical stencil."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('receipt',type=Path)
    ns=p.parse_args()
    raw0,raw1=ns.base.read_bytes(),ns.receipt.read_bytes()
    base,d=json.loads(raw0),json.loads(raw1)
    assert sha256(raw0).hexdigest()==d['base_receipt']
    ids=list(map(tuple,base['column_ids']))
    assert len(ids)==len(set(ids))==125 and d['column_ids']==base['column_ids']
    assert ids[-2:]==[('pole',0),('pole',1)]
    expected=d['eligible_4C2']
    assert expected==[85,117,133,165,189,221,253,285,357]
    assert d['count7_inputs_zero_by_identity_order_and_hash_bound']==base['source_basis_checkpoints']
    for v in base['source_basis_checkpoints'].values():
        assert sha256(ns.base.with_name(v['file']).read_bytes()).hexdigest()==v['sha256']
    def unpack(row):
        s={tuple(k):F(v) for k,v in row['nonzero_left']}
        assert len(s)==len(row['nonzero_left']) and s.keys()<=set(ids)
        return [s.get(k,F(0)) for k in ids]+[F(row['target'])]
    orig=[unpack(row) for row in base['rows']]
    ident={int(i):unpack(row) for i,row in d['identity_rows'].items()}
    olddual=list(map(F,base['separator']['coefficients']))
    assert len(orig)==len(olddual)==117
    assert not any(dot(olddual,[r[j] for r in orig]) for j in range(125))
    assert dot(olddual,[r[-1] for r in orig])==F(base['separator']['target'])
    for i,v in ident.items():
        n,r,*_=base['rows'][i]['target_coordinate']
        if n==3:
            assert not any(v)
        else:
            assert not any(x for k,x in zip(ids,v) if k[0]!='pole' and (k[0]!=5 or k[1] not in (r,r-1)))
    needed={i for i,c in enumerate(olddual) if c}
    full=set(ident)==set(range(117))
    if 'saved_dual_identity_action' in d:
        assert needed<=ident.keys()
        dp=[sum(olddual[i]*ident[i][j] for i in needed) for j in range(126)]
        assert dp==unpack(d['saved_dual_identity_action'])
        for b,t in d['old_dual_shift_decisions'].items():
            scalar=85-int(b)
            tgt=F(base['separator']['target'])+scalar*dp[-1]
            zero=not any(scalar*x for x in dp[:-1])
            assert (zero,bool(zero and tgt),tgt)==(t['left_zero'],t['separates'],F(t['target']))
    else:
        dp=None
    check={}
    for k,ev in d['shifted_results'].items():
        assert full
        scalar=85-int(k)
        assert scalar==ev['pencil_scalar']
        p=[[c+scalar*x for c,x in zip(v,ident[i])] for i,v in enumerate(orig)]
        R,A=rank([v[:-1] for v in p]),rank(p)
        assert (R,A)==(ev['rank'],ev['augmented_rank'])
        if R<A:
            sep=ev['separator']
            z=list(map(F,sep['coefficients']))
            assert len(z)==117 and A==R+1
            assert not any(dot(z,[v[j] for v in p]) for j in range(125))
            y=dot(z,[v[-1] for v in p])
            assert y and y==F(sep['target'])
            check[k]=dict(rank=R,augmented_rank=A,all_125_columns_killed=True,
                          separator_support=sum(map(bool,z)))
        else:
            x=list(map(F,ev['particular']))
            assert len(x)==125 and all(dot(x,v)==v[-1] for v in p)
            check[k]=dict(rank=R,augmented_rank=A,common_substitution=True)
    print(json.dumps(dict(schema='p05-cartan-affine-casimir-pencil-independent-audit-v1',
        receipt=sha256(raw1).hexdigest(),identities_checked=len(ident),
        old_dual_identity_left_support=sum(map(bool,dp[:-1])) if dp is not None else None,
        exact_shifted_results=check,no_physical_replay=True),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
