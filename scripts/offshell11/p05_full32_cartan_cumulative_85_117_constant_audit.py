#!/usr/bin/env python3
"""Audit the preserved negative carry, count-nine support and new constant rows."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_85_joint_low_augmentation_audit import rank
import p05_full32_cartan_cumulative_85_117_constant as X


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('carry',type=Path)
    p.add_argument('new',type=Path)
    a=p.parse_args()
    raw0,raw1,raw2=a.base.read_bytes(),a.carry.read_bytes(),a.new.read_bytes()
    b,c,d=json.loads(raw0),json.loads(raw1),json.loads(raw2)
    assert d['base_receipt']==sha256(raw0).hexdigest()
    assert d['carry_receipt']==sha256(raw1).hexdigest()
    assert len(c['rows'])==26 and c['rows']==d['rows'][:26]
    assert b['column_ids']==c['column_ids']==d['column_ids']
    ids=list(map(tuple,d['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==125 and ids[-2:]==[('pole',0),('pole',1)]
    def unpack(row):
        v={tuple(k):F(x) for k,x in row['nonzero_left']}
        assert len(v)==len(row['nonzero_left']) and v.keys()<=ix.keys()
        return [v.get(k,F(0)) for k in ids]+[F(row['target'])]
    def load(meta):
        raw=a.new.with_name(meta['file']).read_bytes()
        assert sha256(raw).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(raw))
    prefix=[unpack(x) for x in c['rows']]
    old=c['linear_comparison']
    assert old['rank']==old['augmented_rank']==25
    witness=list(map(F,old['particular']))
    assert len(witness)==125 and all(dot(witness,r)==r[-1] for r in prefix)
    def kernel(comp,rows):
        span=[]
        for gen in comp['homogeneous_kernel_sparse']:
            v=[F(0)]*125
            for k,x in gen:
                v[ix[tuple(k)]]=F(x)
            assert not any(dot(v,r) for r in rows)
            span.append(v)
        assert len(span)==rank(span)==125-comp['rank']
        return span
    space=kernel(old,prefix)
    for i,rec in d['priced_sites'].items():
        q=load(rec['artifact'])
        assert q['target']==rec['site']==b['rows'][int(i)]['target_coordinate']
        U2={tuple(k):F(v) for k,v in q['input_valuation2']}
        T={tuple([r,u,tuple(m)]):F(v) for (r,u,m),v in q['d0_pullback']}
        assert len(U2)==len(q['input_valuation2'])==rec['valuation2_stencil_nnz']
        assert all(r+16-m.bit_count()==9 for r,u,m in U2)
        assert X.V.pre_d(U2,0)==T
        counts=Counter(r for r,u,m in T)
        assert rec['d0_pullback_counts_by_r']=={str(k):v for k,v in counts.items()}
        assert [list(k) for k in ids if k[0]==9 and counts[k[1]]]==rec['unresolved_count9_ids']
        R={}
        for (r,u,m),v in T.items():
            if r==0:
                m0,sg=X.J.EV.signed_complement(sum(1<<j for j in m))
                R[0,u,X.C.mask_word(m0)]=v*sg*(-1)**u.bit_count()
        assert R=={(r,u,tuple(m)):F(v) for (r,u,m),v in q['reflected_count7_pullback']}
    if 'reusable_partial_stencils' in d:
        rec=load(d['reusable_partial_stencils'])
        assert rec['site']==b['rows'][rec['old_id']]['target_coordinate']
        for modes,done,acc in rec['partials'].values():
            assert 0<=done<=len(modes) and all(F(v) for k,v in acc)
    suffix=[]
    for row in d['rows'][26:]:
        i=row['linear_row_index']
        assert row['order']==0 and row['target_coordinate']==b['rows'][i]['target_coordinate']
        t=d['priced_sites'][str(i)]
        assert not t['unresolved_count9_ids']
        co=load(d['full_stencil_checkpoints'][str(i)])
        assert co['target']==row['target_coordinate']
        for j,n in ((0,5),(1,7)):
            z=co[f'input_valuation{j}']
            assert len(z)==row['stencil_support'][j]
            assert all(r+16-m.bit_count()==n and F(v) for (r,u,m),v in z)
        val=unpack(row)
        assert val==[x-32*y for x,y in zip(unpack(row['a85_square']),unpack(b['rows'][i]))]
        assert not any(v for v,k in zip(val,ids) if k[0]==9)
        suffix.append(val)
    M=prefix+suffix
    rk,ar=rank([v[:-1] for v in M]),rank(M)
    comp=d['linear_comparison']
    assert (rk,ar)==(comp['rank'],comp['augmented_rank'])
    Q=[[dot(v,r) for v in space]+[r[-1]-dot(witness,r)] for r in suffix]
    q,s=(rank([r[:-1] for r in Q]),rank(Q)) if Q else (0,0)
    assert (rk,ar)==(25+q,25+s)
    if d['gate_decided']:
        v=list(map(F,d['separator']['coefficients']))
        assert len(v)==len(M) and ar==rk+1
        assert not any(dot(v,[r[j] for r in M]) for j in range(125))
        value=dot(v,[r[-1] for r in M])
        assert value and value==F(d['separator']['target'])
    else:
        v=list(map(F,comp['particular']))
        assert len(v)==125 and all(dot(v,r)==r[-1] for r in M)
    kernel(comp,M)
    print(json.dumps(dict(schema='p05-cumulative-85-117-constant-independent-audit-v1',
        receipt=sha256(raw2).hexdigest(),preserved_rows=26,carry_directions_checked=100,
        valuation_two_stencils_checked=len(d['priced_sites']),constant_rows=len(suffix),
        rank=rk,augmented_rank=ar,rank_increment_on_carry=q,augmented_rank_increment_on_carry=s,
        homogeneous_directions=125-rk,common_substitution=not d['gate_decided'],
        exact_separator=d['gate_decided'],no_physical_replay=True),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
