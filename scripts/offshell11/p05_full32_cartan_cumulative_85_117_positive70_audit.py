#!/usr/bin/env python3
"""Verify the exact affine certificate and the stored positive stencils."""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path

from p05_full32_cartan_cumulative_85_117_positive70 import CARRY,AUDIT,PRODUCT,J,L,cl,dot
from p05_full32_cartan_cumulative_85_117_positive70_resume import PRIOR,PRIOR_AUDIT,PART
from p05_full32_cartan_85_joint_low_augmentation_audit import rank


def main():
    p=ArgumentParser(description=__doc__)
    for key in ('carry','carry_audit','new'):
        p.add_argument(key,type=Path)
    p.add_argument('--prior-positive',type=Path)
    p.add_argument('--prior-positive-audit',type=Path)
    a=p.parse_args()
    c0,a0,z0=[h.read_bytes() for h in (a.carry,a.carry_audit,a.new)]
    c,ca,z=map(json.loads,(c0,a0,z0))
    assert sha256(c0).hexdigest()==z['carry_receipt']==ca['receipt']==CARRY
    assert sha256(a0).hexdigest()==z['carry_audit']==AUDIT
    assert z['positive_order']==1 and z['bin']==[7,0] and not z['full_target_chart_certified']
    ids=list(map(tuple,c['column_ids']))
    ix={k:i for i,k in enumerate(ids)}
    assert len(ids)==len(ix)==125 and ids[-2:]==[('pole',0),('pole',1)]
    assert z['retained_column_ids']==c['column_ids']
    assert len(c['rows'])==z['retained_carry_rows']==122
    comp=c['linear_comparison']
    W=list(map(F,comp['particular']))
    H=[]
    for x in comp['homogeneous_kernel_sparse']:
        w=[F(0)]*125
        for k,v in x:
            w[ix[tuple(k)]]=F(v)
        H.append(w)
    assert len(H)==rank(H)==4
    resume=a.prior_positive is not None
    assert resume==(a.prior_positive_audit is not None)
    mat=[]
    for r in c['rows']:
        d={tuple(k):F(x) for k,x in r['nonzero_left']}
        d=[d.get(k,F(0)) for k in ids]
        assert dot(W,d)==F(r['target']) and not any(dot(h,d) for h in H)
        mat.append(d)
    assert rank(mat)==121
    assert 0<=z['metered_total']<=15_000_000
    bind=z['source_binding']
    base_raw=a.new.with_name('p05_full32_cartan_85_joint_constant_r0-20261204.json').read_bytes()
    assert sha256(base_raw).hexdigest()==c['base_receipt']
    assert bind['actual_physical_wave']==json.loads(base_raw)['actual_physical_binding']
    for path,key in [('p05_full32_cartan_85_joint_poles-20261204.json','poles'),
                     ('p05_full32_cartan_pinned_theta_eigenlifts-20261204.json','signed_volume')]:
        assert sha256(a.new.with_name(path).read_bytes()).hexdigest()==bind[key]
    assert bind['ordered_count9_banks']==c['ordered_count9_banks']
    assert bind['count7_banks']==c['shared_input_sources']
    assert bind['normalization_self_plus_9r1']=='G(w) only'
    def load(meta):
        raw=a.new.with_name(meta['file']).read_bytes()
        assert sha256(raw).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(raw))
    first=0
    width=4
    seed_meta={}
    if resume:
        raw,ra=a.prior_positive.read_bytes(),a.prior_positive_audit.read_bytes()
        assert sha256(raw).hexdigest()==z['prior_positive_receipt']==PRIOR
        assert sha256(ra).hexdigest()==z['prior_positive_audit']==PRIOR_AUDIT
        prev,prv_a=map(json.loads,(raw,ra))
        assert prv_a['receipt']==PRIOR and prev['carry_receipt']==CARRY
        assert prv_a['coefficient_rank']==prv_a['augmented_rank']==2
        assert not prev['gate_decided'] and not prev['full_target_chart_certified']
        first=2
        width=2
        assert first==z['first_new_index']==len(prev['read_rows']) and z['inherited_dim']==width
        assert prev['read_rows']==z['original_positive_prefix']
        assert prev['necessary_coordinate_manifest']==z['necessary_coordinate_manifest']
        frame=z['inherited_affine_frame']
        o=list(map(F,frame['origin4']))
        D=[list(map(F,v)) for v in frame['directions4']]
        assert len(o)==4 and len(D)==rank(D)==2 and all(len(v)==4 for v in D)
        for row in prev['read_rows']:
            rr=list(map(F,row['coefficient_row']))
            assert dot(rr,o)==F(row['target_residual']) and not any(dot(rr,v) for v in D)
        f=[list(map(F,v)) for v in frame['lifted_125_coordinates']]
        assert len(f)==3 and len(f[0])==125
        assert f==[[w+dot(h,o) for w,h in zip(W,zip(*H))],*[list(map(lambda h:dot(h,v),zip(*H))) for v in D]]
        assert all(not any(dot(v,row) for v in f[1:]) for row in mat)
        assert all(dot(f[0],row)==F(x['target']) for row,x in zip(mat,c['rows']))
        assert all(int(s)>0 and all((F(s)*x).denominator==1 for x in v)
                   for s,v in zip(frame['integer_scales'],f))
        cert=z['native_resume_certificate']
        assert cert['ancestor']==z['partial_ancestor']==prev['reusable_partial_work']['sha256']==PART
        ancestor=load(prev['reusable_partial_work'])
        assert cert['site']==ancestor['site']==prev['necessary_coordinate_manifest']['candidates'][2]
        assert cert['index']==ancestor['index']==2
        assert cert['label']=='1,0'
        native,off,acc=ancestor['parts']['1,0']
        assert len(native)==cert['native_size']==101 and off==cert['cursor']==94
        assert len(acc)==cert['seed_terms']==3406
        assert native[off]==[cert['first_unread'],cert['first_unread_coefficient']]==[[1,228,52656],'2']
        done={label for label,(terms,n,values) in ancestor['parts'].items() if n==len(terms)}
        assert len(done)==6 and sorted(done)==cert['completed_factors_reused']
        assert cert['native_coefficient_map_equal'] and cert['first_94_not_replayed']
        if '2' in z['row_artifacts']:
            art=load(z['row_artifacts']['2'])
            assert all(art['factors'][label]==ancestor['parts'][label][2] for label in done)
        bank=load(z['projected_source_bank'])
        assert bank['from_carry']==CARRY and bank['with_positive_carry']==PRIOR
        assert bank['denominators']==frame['integer_scales'] and bank['source_binding']==bind
        assert bank['coordinate_names']==z['projected_coordinate_order']
        table=list(map(F,bank['coefficient_table']))
        assert len(set(table))==len(table) and all(table)
        assert sorted(bank['by_head_count'])==['3','5','7','9']
        for key,cols in bank['by_head_count'].items():
            assert len(cols)==3 and list(map(len,cols))==bind['actual_source_head_nnz'][key]
            for col in cols:
                assert len(col)==len({(r,u,m) for r,u,m,j in col})
                assert all(r+16-m.bit_count()==int(key) and 0<=j<len(table) for r,u,m,j in col)
        for col in bank['by_head_count']['9']:
            f1={(u,m):table[j] for r,u,m,j in col if r==1}
            for (u,m),x in f1.items():
                t,s=J.EV.signed_complement(m)
                assert x==s*(-1)**u.bit_count()*f1[u,t]
        seed_meta=dict(inherited_positive_rows=first,inherited_reduced_directions=width,
            checked_resume_cursor=94,saved_stencil_factors_reused=6,
            projected_source_bank_verified=z['projected_source_bank']['sha256'])
    def unpack(v):
        d={tuple(k):F(x) for k,x in v}
        assert len(d)==len(v) and all(d.values())
        return d
    def add(vs):
        out={}
        for v in vs:
            for k,x in v.items():
                t=out.get(k,0)+x
                if t:
                    out[k]=t
                else:
                    out.pop(k,None)
        return out
    @lru_cache(maxsize=65536)
    def from_pairs(m):
        t,e,s=m,0,1
        for j in range(7,-1,-1):
            t,f,h=J.EV.pair(j,t)
            e+=f
            s*=h
        assert (t,s)==J.EV.signed_complement(m) and e==m.bit_count()
        return t,e-8,s
    candidates=z['necessary_coordinate_manifest']['candidates']
    assert z['necessary_coordinate_manifest']['target_chart']==c['positive_order_structural_price']['target_chart']
    assert len(candidates)==len({(u,tuple(m)) for n,r,u,m in candidates})==24
    assert all(n==7 and r==0 and len(m)==9 and u.bit_count()%2==1 for n,r,u,m in candidates)
    ww={cl.sum_weight(x) for x in combinations_with_replacement((24,31),4)}
    for n,r,u,m in candidates:
        wt=cl.sum_weight(m)
        assert tuple(x-y for x,y in zip(wt,L.weights[u])) in ww
        assert not L.spec(4,{(r,u,tuple(m)):1})
    assert z['composition_modes']=={str(v):[list(x) for x in ps] for v,ps in PRODUCT.items()}
    refl_counts={}
    for i,m in z['row_artifacts'].items():
        s=load(m)
        assert s['index']==int(i) and s['site']==candidates[int(i)]
        vals={int(v):unpack(x) for v,x in s['product_by_input_order'].items()}
        assert set(vals)==set(PRODUCT)
        f={k:unpack(w) for k,w in s['factors'].items()}
        assert set(f)=={f'{x},{y}' for ps in PRODUCT.values() for x,y in ps}
        for v,ps in PRODUCT.items():
            assert vals[v]==add(f[f'{x},{y}'] for x,y in ps)
            assert all(r+16-m.bit_count()==5+2*v for r,u,m in vals[v])
        assert unpack(s['square_lower'])==add(vals[v] for v in (0,1,2))
        assert unpack(s['square_count11'])==vals[3]
        assert all(r+16-m.bit_count() in (5,7,9) for r,u,m in unpack(s['linear']))
        rs={}
        for r,u,m in vals[3]:
            t,e,sg=from_pairs(m)
            assert (16+2*r-11-5)//2==3+e and sg in (-1,1)
            assert r+16-t.bit_count()==16+2*r-11
            rs[r]=rs.get(r,0)+1
        refl_counts[i]=rs
    rows=[]
    for i,r in enumerate(z['read_rows'],first):
        assert r['site']==candidates[i] and r['index']==i and str(i) in z['row_artifacts']
        v0,v1,v2=[list(map(F,r['component_reads'][k])) for k in ('square_lower','square_count11','literal_linear')]
        assert len(v0)==len(v1)==len(v2)==width+1
        v=[x+y-32*z for x,y,z in zip(v0,v1,v2)]
        assert list(map(F,r['coefficient_row']))==v[1:] and F(r['target_residual'])==-v[0]
        rows.append(v[1:]+[-v[0]])
    m,n=(rank([r[:-1] for r in rows]),rank(rows)) if rows else (0,0)
    if rows:
        assert [m,n]==[z['read_rows'][-1][key] for key in ('coefficient_rank','augmented_rank')]
    assert z['remaining_selected_coordinates']==candidates[first+len(rows):]
    if z['gate_decided']:
        w=list(map(F,z['affine_separator']['weights']))
        assert len(w)==len(rows) and n==m+1
        assert not any(dot(w,[r[j] for r in rows]) for j in range(width))
        assert dot(w,[r[-1] for r in rows])==F(z['affine_separator']['target'])!=0
        fv=z['fixed_affine_witness']
        if resume and fv is not None:
            t=list(map(F,fv['parameters']))
            k=fv['fixed_by_rows']-first
            assert 0<k<len(rows) and rank([r[:-1] for r in rows[:k]])==width
            assert all(dot(t,r[:-1])==r[-1] for r in rows[:k])
            tq=[x+sum(v[j]*h for v,h in zip(D,t)) for j,x in enumerate(o)]
            assert tq==list(map(F,fv['verified_original_positive_parameters']))
            assert all(dot(tq,list(map(F,r['coefficient_row'])))==F(r['target_residual']) for r in prev['read_rows'])
            assert [x+sum(y[j]*h for y,h in zip(H,tq)) for j,x in enumerate(W)]==list(map(F,fv['full_125_coordinates']))
            residual=rows[-1][-1]-dot(t,rows[-1][:-1])
            assert residual and F(z['affine_separator']['target'])==w[-1]*residual
            seed_meta.update(unique_witness_verified_through_positive_rows=fv['fixed_by_rows'],
                failed_positive_index=first+len(rows)-1,exact_fixed_witness_residual=str(residual))
    elif rows:
        w=list(map(F,z['affine_comparison']['particular']))
        assert n==m and len(w)==width and all(dot(w,z[:-1])==z[-1] for z in rows)
        if z['fixed_affine_witness'] is not None:
            fv=z['fixed_affine_witness']
            assert list(map(F,fv['parameters']))==w and m==width
            if resume:
                tq=[x+sum(v[j]*t for v,t in zip(D,w)) for j,x in enumerate(o)]
                assert tq==list(map(F,fv['verified_original_positive_parameters']))
                assert all(dot(tq,list(map(F,r['coefficient_row'])))==F(r['target_residual']) for r in prev['read_rows'])
            else:
                tq=w
            assert [x+sum(y[j]*t for y,t in zip(H,tq)) for j,x in enumerate(W)]==list(map(F,fv['full_125_coordinates']))
    if z.get('reusable_partial_work'):
        b=load(z['reusable_partial_work'])
        i0=first+len(rows)
        assert b['index']==i0 and b['site']==candidates[i0]
        stage=z['measured_blocker'][0][0]
        if isinstance(stage,list) and stage[0]=='positive inner factor':
            _,i,label,j,r,u,mask=stage
            terms,cursor,acc=b['parts'][label]
            assert i==i0 and j==cursor and terms[j][0]==[r,u,mask]
            unpack(acc)
        if isinstance(stage,list) and stage[0]=='positive affine cochain read':
            _,i,label,j,h,kind,r,u,word=stage
            s=b['physical_progress'][label]
            assert i==i0 and s['cursor']==j and s['entries'][j][:-1]==[h,kind,r,u,word]
            assert len(s['accumulator'])==width+1
    print(json.dumps(dict(schema='p05-cumulative-positive-70-affine-audit-v1',
        receipt=sha256(z0).hexdigest(),preserved_rows=122,carry_rank=121,carrier_coordinates=125,
        directions_verified_on_carry=4,necessary_rows=len(rows),coefficient_rank=m,augmented_rank=n,
        exact_affine_separator=z['gate_decided'],full_block_not_certified=True,
        literal_product_channels_checked=len(z['row_artifacts']),
        count11_reflection_support_by_radical_degree=refl_counts,relative_volume_formula_verified=True,
        signed_physical_wave_and_pole_receipts_verified=True,no_cochain_reads_replayed=True,
        **seed_meta),sort_keys=True,indent=2))


if __name__=='__main__':
    main()
