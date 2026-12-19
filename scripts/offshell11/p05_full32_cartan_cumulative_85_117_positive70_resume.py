#!/usr/bin/env python3
"""Resume the third (7,0) site on the exact two-direction affine family."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
from math import lcm
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_suffix as ST
from p05_full32_cartan_85_joint_low_augmentation_audit import rank

K,V,LC,P,E,S,C,W,L,J,M,B,cl,A=ST.K,ST.V,ST.LC,ST.P,ST.E,ST.S,ST.C,ST.W,ST.L,ST.J,ST.M,ST.B,ST.cl,ST.A
put,accum,mpack,gzwrite=ST.put,ST.accum,ST.mpack,ST.gzwrite
CARRY='9a916f9cff6f0e32bf6d342a03599c1dadbec46384091f9b55f9ee6a808ba55b'
AUDIT='39a17859f62e3e08d093d10686c0807805125144e0c9c27773ec861dc5ced0c8'
PRIOR='7161fa135ae51c755f1b94fff407739dbd104c0cdc949664fd6fe8d297f7ce7f'
PRIOR_AUDIT='588a8d9efaf52a94963f9939d7f27fcc69d3415a950a9ab2a8acb89a060d8878'
PART='ca0253cfb9b10a518265733c0d97555701564fbf6c6c262a00087e48cebbaab3'
WIDTH=3
INDEX=2
PRODUCT={0:[(-1,0),(0,-1)],1:[(-1,1),(0,0),(1,-1)],2:[(0,1),(1,0)],3:[(1,1)]}


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    old=E.hash_check('p05_full32_cartan_cumulative_85_117_final3-20261204.json',CARRY)
    audit=E.hash_check('p05_full32_cartan_cumulative_85_117_final3_audit-20261204.json',AUDIT)
    assert audit['receipt']==CARRY and audit['common_substitution'] and audit['homogeneous_directions']==4
    assert len(old['rows'])==122 and old['constant_and_negative_complete']
    ids=list(map(tuple,old['column_ids']))
    assert len(ids)==len(set(ids))==125 and ids[-2:]==[('pole',0),('pole',1)]
    pos={k:i for i,k in enumerate(ids)}
    c=old['linear_comparison']
    origin=list(map(F,c['particular']))
    directions=[]
    for sparse in c['homogeneous_kernel_sparse']:
        v=[F(0)]*125
        for k,x in sparse:
            v[pos[tuple(k)]]=F(x)
        directions.append(v)
    assert c['rank']==c['augmented_rank']==121 and len(directions)==rank(directions)==4
    prior=E.hash_check('p05_full32_cartan_cumulative_85_117_positive70-20261204.json',PRIOR)
    au=E.hash_check('p05_full32_cartan_cumulative_85_117_positive70_audit-20261204.json',PRIOR_AUDIT)
    assert prior['carry_receipt']==CARRY and au['receipt']==PRIOR
    assert not prior['gate_decided'] and len(prior['read_rows'])==INDEX==au['necessary_rows']
    assert au['coefficient_rank']==au['augmented_rank']==2 and prior['remaining_directions']==2
    assert not prior['full_target_chart_certified'] and prior['reusable_partial_work']['sha256']==PART
    modes=prior['affine_comparison']
    o=list(map(F,modes['particular']))
    ker=[]
    for h in modes['homogeneous_kernel_sparse']:
        ts=[F(0)]*4
        for j,v in h:
            ts[j]=F(v)
        ker.append(ts)
    for r in prior['read_rows']:
        row=list(map(F,r['coefficient_row']))
        assert dot(o,row)==F(r['target_residual']) and not any(dot(v,row) for v in ker)
    assert len(ker)==rank(ker)==2
    def lift(t):
        return [dot(t,v) for v in zip(*directions)]
    origin2=[x+y for x,y in zip(origin,lift(o))]
    directions2=[lift(t) for t in ker]
    assert rank(directions2)==2
    raw_weights=[origin2,*directions2]
    scales=[lcm(*(x.denominator for x in w)) for w in raw_weights]
    weights=[[int(y*s) for y in w] for s,w in zip(scales,raw_weights)]
    assert all([F(y,s) for y in a]==w for a,s,w in zip(weights,scales,raw_weights))

    mt=A.LiveMeter()
    doc=dict(schema='p05-cumulative-85-117-positive-70-native-resume-affine-reads-v1',
        carry_receipt=CARRY,carry_audit=AUDIT,retained_carry_rows=122,retained_column_ids=ids,
        prior_positive_receipt=PRIOR,prior_positive_audit=PRIOR_AUDIT,partial_ancestor=PART,
        first_new_index=INDEX,original_positive_prefix=prior['read_rows'],
        inherited_dim=2,positive_order=1,bin=[7,0],full_target_chart_certified=False,
        inherited_affine_frame=dict(origin4=list(map(str,o)),directions4=[list(map(str,x)) for x in ker],
            lifted_125_coordinates=[list(map(str,v)) for v in raw_weights],integer_scales=list(map(str,scales))),
        no_nonpositive_rows_or_banks_rebuilt=True,composition_modes=PRODUCT,
        projected_coordinate_order=['P(Dx1)-P(y)','P(DK0)','P(DK1)'],
        read_rows=[],row_artifacts={},gate_decided=False,full_membership=False,
        fixed_affine_witness=None,auxiliary_formula='-(1-J)(d1 t1-d H(i_b t1)) for each pole and -(1-J)D G(w) for y',
        regular_formula='(1-J)D G(w) except self-plus (9,1): D G(w)')
    state=None
    def ck():
        K.commit(a.out,doc | dict(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                  elapsed=monotonic()-start,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    ck()
    def load(meta):
        raw=(P/meta['file']).read_bytes()
        assert sha256(raw).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(raw))

    @lru_cache(maxsize=32768)
    def reflected(u,m):
        mm,sg=J.EV.signed_complement(m)
        assert J.EV.signed_complement(mm)==(m,sg)
        return mm,sg*(-1)**u.bit_count()

    try:
        E.hash_check('p05_full32_cartan_pinned_theta_eigenlifts-20261204.json',E.EIGEN)
        base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',old['base_receipt'])
        r1=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
        r2=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',r1['original_receipt'])
        r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',r2['original_receipt'])
        neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
        r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
        manifest=prior['necessary_coordinate_manifest']
        plan=manifest['candidates']
        assert len(plan)==24 and prior['remaining_selected_coordinates']==plan[INDEX:]
        doc['necessary_coordinate_manifest']=manifest
        seed=load(prior['reusable_partial_work'])
        assert seed['index']==INDEX and seed['site']==plan[INDEX]
        assert not seed['stencils'] and not seed['physical_progress'] and not seed['complete_reads']
        done_factors={'-1,0','-1,1','0,-1','0,0','0,1','1,-1'}
        assert set(seed['parts'])==done_factors|{'1,0'}
        assert all(o==len(v) for label,(v,o,u) in seed['parts'].items() if label in done_factors)
        native,cursor,acc=seed['parts']['1,0']
        assert len(native)==101 and cursor==94 and len(acc)==3406
        assert native[cursor]==[[1,228,52656],'2']
        ck()

        mt.part='project_saved_source_coordinates'
        banks={n:[{} for _ in range(WIDTH)] for n in (3,5,7,9)}
        def mix(n,col,w):
            mt.inc(len(col)*sum(bool(x) for x in w))
            for v,x in zip(banks[n],w):
                if x:
                    accum(v,x,col)
        def source_weight(n,r,j):
            return [v[pos[n,r,j]] for v in weights]
        for r,arr in sorted(LC.bank(r4).items()):
            for j,col in enumerate(arr):
                mt.stage=('mix saved count5 column',r,j)
                mix(5,col,source_weight(5,r,j))
        for r,num in enumerate((15,28,12)):
            cols=load(old['shared_input_sources'][f'count7_r{r}'])['columns']
            assert len(cols)==num
            for j,col in enumerate(cols):
                mt.stage=('mix saved count7 column',r,j)
                mix(7,{(rr,u,tuple(m)):F(x) for (rr,u,m),x in col},source_weight(7,r,j))
        for rt,(fm,om) in old['ordered_count9_banks'].items():
            r=int(rt)
            basis=load(om)
            assert basis['fixed_bank_receipt']==fm['sha256'] and basis['column_ids']==[[9,r,j] for j in range(17)]
            if r==1:
                assert basis['normalization']=='G(w)'
            transform=[list(map(F,v)) for v in basis['columns']]
            cols=load(fm)['columns']
            assert len(transform)==17 and all(len(v)==len(cols) for v in transform)
            original=[source_weight(9,r,j) for j in range(17)]
            for j,col in enumerate(cols):
                mt.stage=('mix saved fixed coordinates in ordered count9 bank',r,j)
                v=[sum(a[j]*w[k] for a,w in zip(transform,original)) for k in range(WIDTH)]
                dec={(rr,u,tuple(m)):F(x) for (rr,u,m),x in col}
                assert all(rr==r for rr,u,m in dec)
                mix(9,dec,v)
        for col in banks[9]:
            for (r,u,m),x in col.items():
                if r==1:
                    mm,s=reflected(u,sum(1<<j for j in m))
                    assert x==s*col.get((r,u,C.mask_word(mm)),0)
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        _,pp,_=J.poles()
        for j,v in enumerate(po['exact_negative_parameter_kernel']):
            mt.stage=('bind and mix exact tail',j)
            mix(3,L.lin(v,pp),[-x[pos['pole',j]] for x in weights])
        w,bind=C.stored_wave()
        assert bind==base['actual_physical_binding']
        mt.stage='retain the actual signed physical wave in affine offset'
        mix(3,w,[-scales[0],0,0])
        assert all(r+16-len(m)==n for n,cs in banks.items() for v in cs for r,u,m in v)
        doc['source_binding']=dict(actual_physical_wave=bind,poles=K.POLE,signed_volume=E.EIGEN,
            ordered_count9_banks=old['ordered_count9_banks'],count7_banks=old['shared_input_sources'],
            actual_source_head_nnz={n:list(map(len,v)) for n,v in banks.items()},
            normalization_self_plus_9r1='G(w) only',count11_strategy='literal transposed signed volume and both graph differential terms')
        mt.part='checkpoint_scaled_affine_source_banks'
        coefficient_ids={}
        table=[]
        def encode(h):
            out=[]
            for (r,u,word),x in sorted(h.items()):
                j=coefficient_ids.get(x)
                if j is None:
                    j=len(table)
                    coefficient_ids[x]=j
                    table.append(str(x))
                out.append([r,u,sum(1<<i for i in word),j])
            return out
        mt.stage='save materialized affine source banks for later continuation'
        mt.inc(sum(len(v) for vec in banks.values() for v in vec))
        payload={n:[encode(v) for v in vec] for n,vec in banks.items()}
        filename=a.out.with_name(a.out.stem+'-affine-sources.json.gz')
        doc['projected_source_bank']=gzwrite(filename,dict(schema='p05-positive70-scaled-affine-head-banks-v1',
            from_carry=CARRY,with_positive_carry=PRIOR,
            coordinate_names=doc['projected_coordinate_order'],denominators=list(map(str,scales)),
            coefficient_table=table,by_head_count=payload,source_binding=doc['source_binding']))
        del payload,coefficient_ids,table
        ck()

        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        readers={}
        def section_read(n,r,u,m):
            key=n,r
            h=hh.get((r,tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))),{})
            if not h:
                return [F(0)]*WIDTH
            if key not in readers:
                readers[key]=A.CheckedReader(nodes,banks[n],mt)
            return readers[key].ev(h,u,m,r)

        def split(U,fold):
            by=defaultdict(dict)
            for (r,u,m),x in U.items():
                put(by[r+16-m.bit_count()],(r,u,m),x)
                if fold:
                    w,s=reflected(u,m)
                    put(by[r+16-w.bit_count()],(r,u,w),-s*x)
            return by

        def functional(U):
            z=split(U,True)
            plain=split(U,False)
            terms={}
            for n in (3,5,7,9):
                for kind in ('direct','section'):
                    v={}
                    for table,selfside in ((z,False),(plain,True)):
                        if selfside and n!=9:
                            continue
                        k=n if kind=='direct' else n+2
                        d0=V.pre_d(table.get(k,{}),0)
                        d1=V.pre_d(table.get(k+2,{}),1)
                        for src in (d0,d1):
                            for (r,u,m),c0 in src.items():
                                rr=r-(2 if kind=='section' else 0)
                                assert rr+16-len(m)==n
                                if n==9 and (rr==1)!=selfside:
                                    continue
                                put(v,(rr,u,m),c0)
                    terms[n,kind]=v
            return terms

        q=ST.compiler(mt)
        def projected(U,label):
            vecs=functional(U)
            moving=[(n,kind,r,u,m,x) for (n,kind),v in vecs.items() for (r,u,m),x in v.items()]
            out=[F(0)]*WIDTH
            record=dict(entries=[(n,kind,r,u,m,str(x)) for n,kind,r,u,m,x in moving],
                        cursor=0,accumulator=out)
            state['physical_progress'][label]=record
            for j,(n,kind,r,u,m,x) in enumerate(moving):
                mt.stage=('positive affine cochain read',state['index'],label,j,n,kind,r,u,m)
                if kind=='direct':
                    v=[b.get((r,u,m),0) for b in banks[n]]
                else:
                    v=section_read(n,r,u,m)
                    x=-x
                mt.inc(WIDTH)
                for k,y in enumerate(v):
                    if y:
                        out[k]+=x*y
                record['cursor']=j+1
            state['physical_progress'].pop(label)
            exact=[v/s for v,s in zip(out,scales)]
            state['complete_reads'][label]=list(map(str,exact))
            return exact

        rows=[]
        for i,site in enumerate(plan[INDEX:],INDEX):
            n,r,u,m=site
            ma=sum(1<<j for j in m)
            state=dict(index=i,site=site,parts={},stencils={},physical_progress={},complete_reads={})
            before=mt.work
            mt.part='literal_order_plus_one_stencils'
            linear={}
            square={}
            for k in (-1,0,1):
                mt.stage=('literal singleton mode',i,k,site)
                accum(linear,1,q(n,r,u,ma,k))
            channels={}
            for val,pairs in PRODUCT.items():
                product={}
                for om,im in pairs:
                    label=f'{om},{im}'
                    mt.stage=('positive outer compilation',i,label,site)
                    outer=list(q(n,r,u,ma,om).items())
                    partial={}
                    entry=[[key,str(x)] for key,x in outer]
                    resume=0
                    if i==INDEX and label in seed['parts']:
                        archived,off,z=seed['parts'][label]
                        native=[(tuple(k),F(x)) for k,x in archived]
                        assert len(dict(native))==len(native)==len(outer) and dict(native)==dict(outer)
                        outer,entry=native,archived
                        partial={tuple(k):F(x) for k,x in z}
                        resume=off
                        if label=='1,0':
                            assert resume==94 and native[resume]==((1,228,52656),F(2)) and len(partial)==3406
                            doc['native_resume_certificate']=dict(site=site,index=i,ancestor=PART,
                                label=label,native_size=len(native),cursor=resume,first_unread=native[resume][0],
                                first_unread_coefficient='2',seed_terms=len(partial),completed_factors_reused=sorted(done_factors),
                                native_coefficient_map_equal=True,first_94_not_replayed=True)
                            ck()
                    status=[entry,resume,partial]
                    state['parts'][label]=status
                    for j,((rr,uu,mm),x) in enumerate(outer[resume:],resume):
                        mt.stage=('positive inner factor',i,label,j,rr,uu,mm)
                        inner=q(n+2*om,rr,uu,mm,im)
                        mt.inc(len(inner))
                        accum(partial,x,inner)
                        status[1]=j+1
                    accum(product,1,partial)
                assert all(rr+16-mm.bit_count()==n+2*(val-1) for rr,uu,mm in product)
                channels[val]=product
                if val!=3:
                    accum(square,1,product)
            state['stencils']=dict(linear=mpack(linear),square_lower=mpack(square),
                square_count11=mpack(channels[3]),product_by_input_order={v:mpack(z) for v,z in channels.items()})
            sp=a.out.with_name(a.out.stem+f'-site{i}-stencils.json.gz')
            doc['row_artifacts'][i]=gzwrite(sp,dict(site=site,index=i,**state['stencils'],
                factors={k:mpack(z) for k,(_,_,z) in state['parts'].items()}))
            ck()
            mt.part='physical_five_affine_reads'
            low=projected(square,'square_lower')
            high=projected(channels[3],'square_count11')
            lin=projected(linear,'literal_linear')
            combined=[x+y-32*z for x,y,z in zip(low,high,lin)]
            row=combined[1:]+[-combined[0]]
            rows.append(row)
            m0,a0=rank([r[:-1] for r in rows]),rank(rows)
            doc['read_rows'].append(dict(site=site,index=i,coefficient_row=list(map(str,row[:-1])),
                target_residual=str(row[-1]),component_reads=state['complete_reads'],
                coefficient_rank=m0,augmented_rank=a0,incremental_work=mt.work-before))
            state=None
            if a0>m0:
                eq={j:{i:r[j] for i,r in enumerate(rows) if r[j]} for j in range(2)}
                _,ker=cl.exact_kernel(eq,len(rows))
                z=next(v for v in ker if dot(v,[r[-1] for r in rows]))
                assert all(not dot(z,[r[j] for r in rows]) for j in range(2))
                y=dot(z,[r[-1] for r in rows])
                doc.update(gate_decided=True,affine_separator=dict(weights=list(map(str,z)),target=str(y),
                    checked_against_both_inherited_directions=True,
                    scope='exact affine inconsistency on the full 125-column carry family'))
                ck()
                break
            frame=K.kernel_ids(rows,list(range(2)))
            v=list(map(F,frame['particular']))
            assert all(dot(v,r[:-1])==r[-1] for r in rows)
            doc.update(affine_comparison=frame,remaining_directions=2-m0)
            if m0==2:
                if doc['fixed_affine_witness'] is None:
                    x=[a+sum(h[j]*t for h,t in zip(directions2,v)) for j,a in enumerate(origin2)]
                    tq=[a+sum(h[j]*t for h,t in zip(ker,v)) for j,a in enumerate(o)]
                    assert all(dot(tq,list(map(F,r['coefficient_row'])))==F(r['target_residual']) for r in prior['read_rows'])
                    assert all(sum(x[pos[tuple(k)]]*F(c0) for k,c0 in r['nonzero_left'])==F(r['target']) for r in old['rows'])
                    doc['fixed_affine_witness']=dict(parameters=list(map(str,v)),
                        full_125_coordinates=list(map(str,x)),fixed_by_rows=INDEX+len(rows),
                        verified_original_positive_parameters=list(map(str,tq)),
                        checked_inherited_substitution=True)
                else:
                    assert doc['fixed_affine_witness']['parameters']==list(map(str,v))
            ck()
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if state is not None:
            for q0 in state['parts'].values():
                q0[-1]=mpack(q0[-1])
            for q0 in state['physical_progress'].values():
                q0['accumulator']=list(map(str,q0['accumulator']))
            doc['reusable_partial_work']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),state)
    finally:
        doc['remaining_selected_coordinates']=doc.get('necessary_coordinate_manifest',{}).get('candidates',[])[INDEX+len(doc['read_rows']):]
        ck()


if __name__=='__main__':
    main()
