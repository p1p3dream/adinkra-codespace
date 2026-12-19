#!/usr/bin/env python3
"""Audit the six-site carry without evaluating any physical rows again."""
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
    p=ArgumentParser(description=__doc__)
    for k in ('base','pricing','carry','new'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    raw0,raw1,raw2,raw3=[x.read_bytes() for x in (a.base,a.pricing,a.carry,a.new)]
    base,pricing,carry,d=map(json.loads,(raw0,raw1,raw2,raw3))
    assert d['base_receipt']==sha256(raw0).hexdigest()
    assert d['pricing_receipt']==sha256(raw1).hexdigest()
    assert d['carry_receipt']==sha256(raw2).hexdigest()
    assert len(carry['rows'])==36 and d['rows'][:36]==carry['rows']
    assert pricing['rows']==carry['rows'][:30]
    assert d['column_ids']==carry['column_ids']==pricing['column_ids']==base['column_ids']
    ids=list(map(tuple,d['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==125 and ids[-2:]==[('pole',0),('pole',1)]
    i92=[ix[(9,2,i)] for i in range(17)]
    plan=[32,33,34,35,36,48]
    assert plan==d['supported_site_order']==carry['remaining_supported_sites']
    assert d['ordered_source_bank']==carry['ordered_source_bank']
    assert d['fixed_stabilizer_bank']==carry['fixed_stabilizer_bank']

    def load(meta):
        b=a.new.with_name(meta['file']).read_bytes()
        assert sha256(b).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(b))
    def unpack(row):
        v={tuple(k):F(x) for k,x in row['nonzero_left']}
        assert len(v)==len(row['nonzero_left']) and v.keys()<=ix.keys()
        return [v.get(k,F(0)) for k in ids]+[F(row['target'])]
    book=load(d['ordered_source_bank'])
    assert book['column_ids']==[[9,2,j] for j in range(17)]
    assert book['fixed_bank_receipt']==d['fixed_stabilizer_bank']['sha256']
    nk=[list(map(F,v)) for v in book['columns']]
    assert len(nk)==rank(nk)==17 and all(len(v)==113 for v in nk)
    fixed=[{(r,u,tuple(m)):F(x) for (r,u,m),x in row}
           for row in load(d['fixed_stabilizer_bank'])['columns']]
    assert len(fixed)==113

    for key,s in d['new_stencils'].items():
        i=int(key)
        assert i in plan
        if i==32:
            assert s==carry['new_stencils']['32']
        src=pricing['priced_sites'][key]['artifact']
        a01,a2=load(s),load(src)
        assert a01['source_valuation2_receipt']==src['sha256']
        assert a01['target']==a2['target']==base['rows'][i]['target_coordinate']
        f2={(r,u,tuple(m)):F(x) for (r,u,m),x in a2['d0_pullback'] if r==2}
        assert not any(r==1 for (r,u,m),x in a2['d0_pullback'])
        leaf=[sum(x*w.get(k,0) for k,x in f2.items()) for w in fixed]
        assert [(j,str(x)) for j,x in enumerate(leaf) if x]==[tuple(v) for v in a01['leaf_9r2_fixed_support']]
        assert [dot(v,leaf) for v in nk]==list(map(F,a01['ordered_9r2_read']))
        for j,n in ((0,5),(1,7)):
            assert all(r+16-m.bit_count()==n and F(x) for (r,u,m),x in a01[f'input_valuation{j}'])
    if 'reusable_partial_stencils' in d:
        part=load(d['reusable_partial_stencils'])
        assert base['rows'][part['old_id']]['target_coordinate']==part['site']
        for outer,done,acc in part['parts'].values():
            assert 0<=done<=len(outer) and all(F(x) for k,x in acc)
    prefix=[unpack(r) for r in carry['rows']]
    suffix=[]
    for k,r in enumerate(d['rows'][36:]):
        i=plan[k]
        assert r['linear_row_index']==i and r['order']==0
        a01=load(d['new_stencils'][str(i)])
        assert r['target_coordinate']==a01['target']
        val=unpack(r)
        assert val==[x-32*y for x,y in zip(unpack(r['a85_square']),unpack(base['rows'][i]))]
        assert [val[j] for j in i92]==list(map(F,a01['ordered_9r2_read']))
        assert not any(v for k,v in zip(ids,val) if k[:2]==(9,1))
        suffix.append(val)
    assert d['remaining_supported_sites']==plan[len(suffix):]
    mat=prefix+suffix
    cmp=d['linear_comparison']
    m,s=rank([v[:-1] for v in mat]),rank(mat)
    assert (m,s)==(cmp['rank'],cmp['augmented_rank'])

    def make_kernel(comp,rows):
        ker=[]
        for vec in comp['homogeneous_kernel_sparse']:
            q=[F(0)]*125
            for k,v in vec:
                q[ix[tuple(k)]]=F(v)
            assert not any(dot(q,r) for r in rows)
            ker.append(q)
        assert len(ker)==rank(ker)==125-comp['rank']
        return ker
    old=carry['linear_comparison']
    assert old['rank']==old['augmented_rank']==35
    old_part=list(map(F,old['particular']))
    assert len(old_part)==125 and all(dot(old_part,r)==r[-1] for r in prefix)
    space=make_kernel(old,prefix)
    assert len(space)==90
    Q=[[dot(v,r) for v in space]+[r[-1]-dot(old_part,r)] for r in suffix]
    u,v=(rank([r[:-1] for r in Q]),rank(Q)) if Q else (0,0)
    assert (m,s)==(35+u,35+v)
    if d['gate_decided']:
        sep=list(map(F,d['separator']['coefficients']))
        assert len(sep)==len(mat) and s==m+1
        assert not any(dot(sep,[r[j] for r in mat]) for j in range(125))
        z=dot(sep,[r[-1] for r in mat])
        assert z and z==F(d['separator']['target'])
    else:
        x=list(map(F,cmp['particular']))
        assert len(x)==125 and all(dot(x,r)==r[-1] for r in mat)
    make_kernel(cmp,mat)
    print(json.dumps(dict(schema='p05-cumulative-85-117-six-9r2-only-sites-audit-v1',
        receipt=sha256(raw3).hexdigest(),preserved_rows=36,carry_directions_checked=90,
        exact_rank=m,augmented_rank=s,rank_increment_on_carry=u,augmented_rank_increment_on_carry=v,
        common_substitution=not d['gate_decided'],exact_separator=d['gate_decided'],
        new_rows=len(suffix),homogeneous_directions=125-m,no_physical_replay=True,
        exact_ordered_9r2_restrictions_checked=len(d['new_stencils'])),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
