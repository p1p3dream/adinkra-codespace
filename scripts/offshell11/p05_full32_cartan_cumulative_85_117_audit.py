#!/usr/bin/env python3
"""Independently audit a literal cumulative Casimir-product checkpoint."""
from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
from hashlib import sha256
from pathlib import Path
import json

from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('base',type=Path)
    parser.add_argument('new',type=Path)
    parser.add_argument('--leading',type=Path)
    parser.add_argument('--carry',type=Path)
    a=parser.parse_args()
    b0,b1=a.base.read_bytes(),a.new.read_bytes()
    base,d=json.loads(b0),json.loads(b1)
    assert sha256(b0).hexdigest()==d['base_receipt']
    assert d['projected_rectangle_not_squared'] and d['column_ids']==base['column_ids']
    ids=list(map(tuple,d['column_ids']))
    assert len(ids)==len(set(ids))==125 and ids[-2:]==[('pole',0),('pole',1)]
    ix={k:i for i,k in enumerate(ids)}
    def unpack(row):
        v={tuple(k):F(c) for k,c in row['nonzero_left']}
        assert len(v)==len(row['nonzero_left']) and v.keys()<=ix.keys()
        return [v.get(k,F(0)) for k in ids]+[F(row['target'])]
    for q in d['source_basis_checkpoints'].values():
        assert sha256(a.base.with_name(q['file']).read_bytes()).hexdigest()==q['sha256']
    if 'leading_evaluation_matrix' in d:
        e=[list(map(F,r)) for r in d['leading_evaluation_matrix']]
        assert len(e)==2 and all(len(r)==2 for r in e) and rank(e)==2
    mat=[]
    for i,row in enumerate(d['rows']):
        old_id,site=d['ordered_negative_targets'][i]
        assert row['target_coordinate']==site and row['linear_row_index']==old_id
        n,r,*_=site
        assert n==(1 if i<2 else 3)
        assert row['order']==(n-5)//2
        actual=unpack(row)
        sq=unpack(row['a85_square'])
        if old_id is None:
            assert actual==sq and row['stencil_support'][1]==0
            assert not any(x for x,k in zip(actual,ids) if k[0] not in (5,'pole'))
        else:
            assert site==base['rows'][old_id]['target_coordinate']
            assert actual==[x-32*y for x,y in zip(sq,unpack(base['rows'][old_id]))]
            assert not any(x for x,k in zip(actual,ids) if k[0] not in (5,7,'pole'))
        mat.append(actual)
    m,s=rank([v[:-1] for v in mat]) if mat else 0,rank(mat) if mat else 0
    if mat:
        cmp=d['linear_comparison']
        assert (m,s)==(cmp['rank'],cmp['augmented_rank'])
        if d['gate_decided']:
            v=list(map(F,d['separator']['coefficients']))
            assert len(v)==len(mat) and s==m+1
            assert not any(dot(v,[r[j] for r in mat]) for j in range(125))
            z=dot(v,[r[-1] for r in mat])
            assert z and z==F(d['separator']['target'])
        else:
            v=list(map(F,cmp['particular']))
            assert len(v)==125 and all(dot(v,r)==r[-1] for r in mat)
        basis=[]
        for sparse in cmp['homogeneous_kernel_sparse']:
            v=[F(0)]*125
            for k,c in sparse:
                v[ix[tuple(k)]]=F(c)
            assert not any(dot(v,r) for r in mat)
            basis.append(v)
        assert len(basis)==rank(basis)==125-m
    history={}
    if a.leading is not None:
        raw=a.leading.read_bytes()
        leading=json.loads(raw)
        assert len(leading['rows'])==2 and d['rows'][:2]==leading['rows']
        assert leading['column_ids']==d['column_ids']
        lc=leading['linear_comparison']
        assert lc['rank']==lc['augmented_rank']==1
        prior=list(map(F,lc['particular']))
        assert len(prior)==125 and all(dot(prior,r)==r[-1] for r in mat[:2])
        space=[]
        for direction in lc['homogeneous_kernel_sparse']:
            v=[F(0)]*125
            for k,x in direction:
                v[ix[tuple(k)]]=F(x)
            assert not any(dot(v,r) for r in mat[:2])
            space.append(v)
        assert len(space)==rank(space)==124
        quotient=[[dot(v,r) for v in space]+[r[-1]-dot(prior,r)] for r in mat[2:]]
        qr,qa=(rank([r[:-1] for r in quotient]),rank(quotient)) if quotient else (0,0)
        assert (m,s)==(1+qr,1+qa)
        history=dict(leading_receipt=sha256(raw).hexdigest(),
                     leading_rows_preserved=2,leading_directions_checked=124,
                     added_rank_on_carry=qr,added_augmented_rank_on_carry=qa)
    if a.carry is not None:
        raw=a.carry.read_bytes()
        carry=json.loads(raw)
        assert sha256(raw).hexdigest()==d['carry_receipt']
        assert carry['rows']==d['rows'][:15] and len(carry['rows'])==15
        assert carry['column_ids']==d['column_ids']
        assert carry['ordered_negative_targets']==d['ordered_negative_targets']
        lc=carry['linear_comparison']
        assert lc['rank']==lc['augmented_rank']==14
        prior=list(map(F,lc['particular']))
        assert len(prior)==125 and all(dot(prior,r)==r[-1] for r in mat[:15])
        space=[]
        for direction in lc['homogeneous_kernel_sparse']:
            x=[F(0)]*125
            for k,v in direction:
                x[ix[tuple(k)]]=F(v)
            assert not any(dot(x,r) for r in mat[:15])
            space.append(x)
        assert len(space)==rank(space)==111
        quotient=[[dot(v,r) for v in space]+[r[-1]-dot(prior,r)] for r in mat[15:]]
        qr,qa=(rank([r[:-1] for r in quotient]),rank(quotient)) if quotient else (0,0)
        assert (m,s)==(14+qr,14+qa)
        for j,b in d['saved_stencils'].items():
            j=int(j)
            st=a.new.with_name(b['file']).read_bytes()
            assert sha256(st).hexdigest()==b['sha256']
            st=json.loads(gzip.decompress(st))
            assert st['target']==d['ordered_negative_targets'][j][1]
            for v,n in ((0,5),(1,7)):
                cov=st[f'input_valuation{v}']
                assert len(cov)==len({tuple(k) for k,x in cov})
                assert all(r+16-w.bit_count()==n and F(x) for (r,u,w),x in cov)
                if j<len(mat):
                    assert len(cov)==d['rows'][j]['stencil_support'][v]
        if 'reusable_partial_stencils' in d:
            b=d['reusable_partial_stencils']
            z=a.new.with_name(b['file']).read_bytes()
            assert sha256(z).hexdigest()==b['sha256']
            partial=json.loads(gzip.decompress(z))
            assert partial['row']==len(mat) and partial['site']==d['ordered_negative_targets'][len(mat)][1]
            for _,_,factor,done,acc in partial['parts'].values():
                assert 0<=done<=len(factor) and all(F(x) for k,x in acc)
        history.update(carry_receipt=sha256(raw).hexdigest(),preserved_carry_rows=15,
                       carry_homogeneous_directions_checked=111,
                       suffix_rank_increment=qr,suffix_augmented_rank_increment=qa,
                       stencil_hashes_checked=len(d['saved_stencils']))
    print(json.dumps(dict(schema='p05-cartan-cumulative-85-117-independent-audit-v1',
        receipt=sha256(b1).hexdigest(),rows=len(mat),rank=m,augmented_rank=s,
        exact_separator=d['gate_decided'],common_substitution=bool(mat) and not d['gate_decided'],
        homogeneous_directions=125-m,all_negative_rows_checked=len(mat)==26,
        no_physical_replay=True,**history),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
