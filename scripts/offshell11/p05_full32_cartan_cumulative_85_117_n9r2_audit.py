#!/usr/bin/env python3
"""Audit (9,2) coordinate certificates and the exact cumulative carry."""
from argparse import ArgumentParser
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path

from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('base',type=Path)
    p.add_argument('carry',type=Path)
    p.add_argument('new',type=Path)
    p.add_argument('--partial-out',type=Path)
    p.add_argument('--resume-cap',type=Path)
    p.add_argument('--resume-partial',type=Path)
    a=p.parse_args()
    raw0,raw1,raw2=a.base.read_bytes(),a.carry.read_bytes(),a.new.read_bytes()
    b,c,d=json.loads(raw0),json.loads(raw1),json.loads(raw2)
    assert d['base_receipt']==sha256(raw0).hexdigest()
    assert d['carry_receipt']==sha256(raw1).hexdigest()
    assert len(c['rows'])==30 and c['rows']==d['rows'][:30]
    assert b['column_ids']==c['column_ids']==d['column_ids']
    ids=list(map(tuple,d['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    i92=[ix[(9,2,j)] for j in range(17)]
    assert len(ids)==len(ix)==125 and ids[-2:]==[('pole',0),('pole',1)]
    assert all(not any(tuple(k)[:2]==(9,2) for k,v in row['nonzero_left']) for row in c['rows'])
    assert d['supported_site_order']==list(range(26,37))+[48]
    def unpack(row):
        v={tuple(k):F(x) for k,x in row['nonzero_left']}
        assert len(v)==len(row['nonzero_left']) and v.keys()<=ix.keys()
        return [v.get(k,F(0)) for k in ids]+[F(row['target'])]
    def load(meta):
        raw=a.new.with_name(meta['file']).read_bytes()
        assert sha256(raw).hexdigest()==meta['sha256']
        if 'compressed_bytes' in meta:
            assert len(raw)==meta['compressed_bytes']
        return json.loads(gzip.decompress(raw))
    prefix=[unpack(r) for r in c['rows']]
    old=c['linear_comparison']
    assert old['rank']==old['augmented_rank']==29
    x0=list(map(F,old['particular']))
    assert len(x0)==125 and all(dot(x0,r)==r[-1] for r in prefix)
    def kernel(comp,rows):
        basis=[]
        for sparse in comp['homogeneous_kernel_sparse']:
            v=[F(0)]*125
            for k,x in sparse:
                v[ix[tuple(k)]]=F(x)
            assert not any(dot(v,r) for r in rows)
            basis.append(v)
        assert len(basis)==rank(basis)==125-comp['rank']
        return basis
    space=kernel(old,prefix)
    fixed=[]
    root=[]
    contracted=[]
    newbasis=[]
    partial_cert=None
    resume_checks={}
    if 'fixed_stabilizer_bank' in d:
        meta=d['fixed_stabilizer_bank']
        assert [meta[k] for k in ('ambient','Cartan','ideal')]==[59,21,38]
        fb=load(meta)
        for row in fb['columns']:
            v={(r,u,tuple(m)):F(x) for (r,u,m),x in row}
            assert len(v)==len(row) and all(r==2 and len(m)==9 for r,u,m in v)
            fixed.append(v)
        assert len(fixed)==meta['exact_stabilizer_vectors']==meta['modular_stabilizer_nullity']
        width=len(fixed)
        def row(data):
            x=dict((int(j),F(x)) for j,x in data)
            assert len(x)==len(data) and all(0<=j<width for j in x)
            return [x.get(j,F(0)) for j in range(width)]
        root=[row(z['fixed_bank_row']) for z in d.get('root_pivot_rows',[])]
        if root:
            assert len(root)==rank(root)==d['global_root_rank']
        contracted=[row(z['fixed_bank_row']) for z in d.get('coefficient_contraction_rows',[])]
        if contracted:
            assert len(contracted)==d['coefficient_contraction_rank']
            assert len(root)==width-38 and rank(root+contracted)==len(root)+len(contracted)
        if 'ordered_source_bank' in d:
            n=load(d['ordered_source_bank'])
            assert n['fixed_bank_receipt']==meta['sha256'] and (n['count'],n['r'])==(9,2)
            assert len(contracted)==21 and len(root)==width-38
            assert n['column_ids']==[[9,2,j] for j in range(17)]
            newbasis=[list(map(F,x)) for x in n['columns']]
            assert len(newbasis)==rank(newbasis)==17
            assert all(len(x)==width and not any(dot(x,r) for r in root+contracted) for x in newbasis)
            assert n['columns']==d['final_coordinate_kernel']
        elif a.partial_out is not None:
            from p05_full32_cartan_cumulative_85_117_n9r2 import cl
            assert not a.partial_out.exists() and root and contracted
            eq=root+contracted
            sz,vectors=cl.exact_kernel({i:{j:x for j,x in enumerate(r) if x}
                                        for i,r in enumerate(eq)},width)
            assert sz==rank(eq) and len(vectors)==rank(vectors)==width-sz
            assert all(not any(dot(v,r) for r in eq) for v in vectors)
            assert len(root)==width-38
            z=dict(schema='p05-cumulative-85-117-9r2-partial-coordinate-kernel-v1',
                   exact_fixed_bank_receipt=meta['sha256'],capped_receipt=sha256(raw2).hexdigest(),
                   fixed_width=width,root_rank=len(root),contraction_rank=len(contracted),
                   stacked_rank=sz,partial_nullity=len(vectors),expected_full_nullity=17,
                   contraction_rank_still_needed=21-len(contracted),
                   coordinate_vectors=[[str(x) for x in v] for v in vectors],
                   partial_kernel_is_not_the_ordered_source=True,no_new_physical_reads=True)
            pbytes=(json.dumps(z,sort_keys=True,indent=2)+'\n').encode()
            a.partial_out.write_bytes(pbytes)
            partial_cert=dict(file=a.partial_out.name,sha256=sha256(pbytes).hexdigest(),
                               dimension=len(vectors),contraction_rank_still_needed=21-len(contracted))
        if a.resume_cap is not None:
            assert a.resume_partial is not None
            rawcap,rawpart=a.resume_cap.read_bytes(),a.resume_partial.read_bytes()
            assert sha256(rawcap).hexdigest()==d['cap_receipt']
            assert sha256(rawpart).hexdigest()==d['inherited_partial_receipt']
            cap,part=json.loads(rawcap),json.loads(rawpart)
            assert cap['root_pivot_rows']==d['root_pivot_rows']
            assert cap['coefficient_contraction_rows']==d['coefficient_contraction_rows'][:18]
            assert part['exact_fixed_bank_receipt']==meta['sha256'] and part['capped_receipt']==d['cap_receipt']
            U=[list(map(F,v)) for v in part['coordinate_vectors']]
            assert len(U)==rank(U)==20 and all(len(v)==113 for v in U)
            assert all(not any(dot(v,r) for r in root+contracted[:18]) for v in U)
            gains=d.get('new_contraction_rows',[])
            assert gains==d['coefficient_contraction_rows'][18:]
            checked=[]
            for i,q in enumerate(gains):
                z={(2,u,tuple(m)):F(v) for (u,m),v in q['literal_leaf_dual']}
                assert len(z)==len(q['literal_leaf_dual'])
                fixedrow=[sum(x*w.get(k,0) for k,x in z.items()) for w in fixed]
                assert fixedrow==contracted[18+i]
                g={int(k):F(v) for k,v in q['on_partial_kernel']}
                y=[g.get(j,F(0)) for j in range(20)]
                assert y==[dot(x,fixedrow) for x in U]
                checked.append(y)
            if checked:
                assert len(checked)==rank(checked)
            if newbasis:
                P=[list(map(F,v)) for v in d['twenty_coordinate_kernel']]
                assert len(P)==rank(P)==17
                assert all(not any(dot(x,q) for q in checked) for x in P)
                assert newbasis==[[sum(c*v[j] for c,v in zip(x,U)) for j in range(113)] for x in P]
                assert d['stacked_exact_rank']==96
            resume_checks=dict(old_root_and_contraction_rows_preserved=93,
                               inherited_partial_directions_checked=20,
                               new_literal_duals_checked=len(gains))
    for key,bank in d['new_stencils'].items():
        i=int(key)
        a01=load(bank)
        source=c['priced_sites'][key]['artifact']
        assert a01['source_valuation2_receipt']==source['sha256']
        a2=load(source)
        assert a01['target']==a2['target']==b['rows'][i]['target_coordinate']
        f2={(r,u,tuple(w)):F(x) for (r,u,w),x in a2['d0_pullback'] if r==2}
        assert not any(r==1 for (r,u,w),x in a2['d0_pullback'])
        v=[sum(x*col.get(k,0) for k,x in f2.items()) for col in fixed]
        assert [(j,str(x)) for j,x in enumerate(v) if x]==[tuple(q) for q in a01['leaf_9r2_fixed_support']]
        assert len(newbasis)==17
        zz=[dot(y,v) for y in newbasis]
        assert zz==list(map(F,a01['ordered_9r2_read']))
        for mode,expected in ((0,5),(1,7)):
            cov=a01[f'input_valuation{mode}']
            assert all(r+16-m.bit_count()==expected and F(x) for (r,u,m),x in cov)
    if 'reusable_partial_stencils' in d:
        part=load(d['reusable_partial_stencils'])
        assert b['rows'][part['old_id']]['target_coordinate']==part['site']
        for outer,done,acc in part['parts'].values():
            assert 0<=done<=len(outer) and all(F(x) for k,x in acc)
    suffix=[]
    for pos,row in enumerate(d['rows'][30:]):
        i=row['linear_row_index']
        assert i==d['supported_site_order'][pos] and row['order']==0
        s=load(d['new_stencils'][str(i)])
        assert row['target_coordinate']==s['target']
        y=unpack(row)
        assert y==[x-32*z for x,z in zip(unpack(row['a85_square']),unpack(b['rows'][i]))]
        assert [y[j] for j in i92]==list(map(F,s['ordered_9r2_read']))
        assert not any(x for x,k in zip(y,ids) if k[:2]==(9,1))
        suffix.append(y)
    M=prefix+suffix
    rk,ar=rank([v[:-1] for v in M]),rank(M)
    comp=d['linear_comparison']
    assert (rk,ar)==(comp['rank'],comp['augmented_rank'])
    Q=[[dot(v,r) for v in space]+[r[-1]-dot(x0,r)] for r in suffix]
    q,s=(rank([r[:-1] for r in Q]),rank(Q)) if Q else (0,0)
    assert (rk,ar)==(29+q,29+s)
    if d['gate_decided']:
        v=list(map(F,d['separator']['coefficients']))
        assert len(v)==len(M) and ar==rk+1
        assert not any(dot(v,[r[j] for r in M]) for j in range(125))
        z=dot(v,[r[-1] for r in M])
        assert z and z==F(d['separator']['target'])
    else:
        v=list(map(F,comp['particular']))
        assert len(v)==125 and all(dot(v,r)==r[-1] for r in M)
    kernel(comp,M)
    print(json.dumps(dict(schema='p05-cumulative-85-117-9r2-independent-audit-v1',
        receipt=sha256(raw2).hexdigest(),preserved_rows=30,carry_directions_checked=96,
        fixed_stabilizer_width=len(fixed),root_rank=len(root),contraction_rank=len(contracted),
        ordered_9r2_source_count=len(newbasis),saved_restrictions_checked=len(d['new_stencils']),
        new_rows=len(suffix),rank=rk,augmented_rank=ar,rank_increment_on_carry=q,
        augmented_rank_increment_on_carry=s,homogeneous_directions=125-rk,
        common_substitution=not d['gate_decided'],exact_separator=d['gate_decided'],
        reusable_partial_coordinate_certificate=partial_cert,no_physical_replay=True,
        **resume_checks),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
