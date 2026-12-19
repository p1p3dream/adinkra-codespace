#!/usr/bin/env python3
"""Bounded exact (7,0) necessary reads on the four-direction affine family."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_suffix as ST
from p05_full32_cartan_85_joint_low_augmentation_audit import rank

K,V,LC,P,E,S,C,W,L,J,M,B,cl,A=ST.K,ST.V,ST.LC,ST.P,ST.E,ST.S,ST.C,ST.W,ST.L,ST.J,ST.M,ST.B,ST.cl,ST.A
put,accum,mpack,gzwrite=ST.put,ST.accum,ST.mpack,ST.gzwrite
CARRY='9a916f9cff6f0e32bf6d342a03599c1dadbec46384091f9b55f9ee6a808ba55b'
AUDIT='39a17859f62e3e08d093d10686c0807805125144e0c9c27773ec861dc5ced0c8'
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
    weights=[origin,*directions]
    mt=A.LiveMeter()
    doc=dict(schema='p05-cumulative-85-117-positive-70-necessary-affine-reads-v1',
        carry_receipt=CARRY,carry_audit=AUDIT,retained_carry_rows=122,retained_column_ids=ids,
        inherited_dim=4,positive_order=1,bin=[7,0],full_target_chart_certified=False,
        no_nonpositive_rows_or_banks_rebuilt=True,composition_modes=PRODUCT,
        projected_coordinate_order=['P(Dx0)-P(y)','P(DH0)','P(DH1)','P(DH2)','P(DH3)'],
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
        mt.part='target_necessary_coordinate_preflight'
        keys,chart=A.chart(4,7,0,mt)
        assert chart==old['positive_order_structural_price']['target_chart'] and chart['ideal']==24
        assert all(len(word)==9 for u,word in keys)
        # Raw coefficient evaluations in the same pinned ideal realization.
        # Diversity is for early obstruction only, not a basis assertion.
        groups=defaultdict(list)
        for u,word in keys:
            groups[u].append(word)
        choose=lambda v:sha256(repr(v).encode()).digest()
        pools=[]
        for u,words in groups.items():
            words.sort(key=lambda word:choose((u,word)))
            pools.append((u,words))
        pools.sort(key=lambda uw:choose(uw[0]))
        plan=[(7,0,u,words[0]) for u,words in pools[:24]]
        assert len(plan)==24 and len(set(plan))==24
        doc['necessary_coordinate_manifest']=dict(target_chart=chart,
            scope='literal native coefficient evaluations, no spanning or independence claim',
            candidates=plan,actual_layout='(head count, radical lambda degree, active mask, packed exterior word)')
        ck()

        mt.part='project_saved_source_coordinates'
        banks={n:[{} for _ in range(5)] for n in (3,5,7,9)}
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
                v=[sum(a[j]*w[k] for a,w in zip(transform,original)) for k in range(5)]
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
        mix(3,w,[-1,0,0,0,0])
        assert all(r+16-len(m)==n for n,cs in banks.items() for v in cs for r,u,m in v)
        doc['source_binding']=dict(actual_physical_wave=bind,poles=K.POLE,signed_volume=E.EIGEN,
            ordered_count9_banks=old['ordered_count9_banks'],count7_banks=old['shared_input_sources'],
            actual_source_head_nnz={n:list(map(len,v)) for n,v in banks.items()},
            normalization_self_plus_9r1='G(w) only',count11_strategy='literal transposed signed volume and both graph differential terms')
        ck()

        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        readers={}
        def section_read(n,r,u,m):
            key=n,r
            h=hh.get((r,tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))),{})
            if not h:
                return [F(0)]*5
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
            out=[F(0)]*5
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
                mt.inc(5)
                for k,y in enumerate(v):
                    if y:
                        out[k]+=x*y
                record['cursor']=j+1
            state['physical_progress'].pop(label)
            state['complete_reads'][label]=list(map(str,out))
            return out

        rows=[]
        for i,site in enumerate(plan):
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
                    status=[entry,0,partial]
                    state['parts'][label]=status
                    for j,((rr,uu,mm),x) in enumerate(outer):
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
                eq={j:{i:r[j] for i,r in enumerate(rows) if r[j]} for j in range(4)}
                _,ker=cl.exact_kernel(eq,len(rows))
                z=next(v for v in ker if dot(v,[r[-1] for r in rows]))
                assert all(not dot(z,[r[j] for r in rows]) for j in range(4))
                y=dot(z,[r[-1] for r in rows])
                doc.update(gate_decided=True,affine_separator=dict(weights=list(map(str,z)),target=str(y),
                    checked_against_all_four_inherited_directions=True,
                    scope='exact affine inconsistency on the full 125-column carry family'))
                ck()
                break
            frame=K.kernel_ids(rows,list(range(4)))
            v=list(map(F,frame['particular']))
            assert all(dot(v,r[:-1])==r[-1] for r in rows)
            doc.update(affine_comparison=frame,remaining_directions=4-m0)
            if m0==4:
                if doc['fixed_affine_witness'] is None:
                    x=[a+sum(h[j]*t for h,t in zip(directions,v)) for j,a in enumerate(origin)]
                    assert all(sum(x[pos[tuple(k)]]*F(c0) for k,c0 in r['nonzero_left'])==F(r['target']) for r in old['rows'])
                    doc['fixed_affine_witness']=dict(parameters=list(map(str,v)),
                        full_125_coordinates=list(map(str,x)),fixed_by_rows=len(rows),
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
        doc['remaining_selected_coordinates']=doc.get('necessary_coordinate_manifest',{}).get('candidates',[])[len(doc['read_rows']):]
        ck()


if __name__=='__main__':
    main()
