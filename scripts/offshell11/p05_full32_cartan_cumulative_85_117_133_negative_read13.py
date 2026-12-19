#!/usr/bin/env python3
"""Finish site 13 signed field reads, then construct local prefixes for site 12 within budget."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_suffix as X
import p05_full32_cartan_cumulative_85_117_site104_finish as Y
from p05_full32_cartan_85_joint_low_augmentation_audit import rank

K,V,LC,P,E,S,C,W,L,J,M,cl,A,H=X.K,X.V,X.LC,X.P,X.E,X.S,X.C,X.W,X.L,X.J,X.M,X.cl,X.A,X.H
put,accum,mpack,gzwrite=X.put,X.accum,X.mpack,X.gzwrite
CARRY='2a1076aab0c5e52db18dec66535cd6af722eae50c489591f5d4e04fe3eaaf5c1'
AUDIT='a099a35c23ba2949134bdc8795d986d5229657da46db9441e51215beee7def8d'
CHART='b0cab7096ab7041ef9f483d07b216a310291501df284a03979243371075fcae9'
QLIT='1a55b4e4056cb7f089103f238148f8ae66ce631116e2621d4ea1e34de00f6c9a'
ORDERED='9a916f9cff6f0e32bf6d342a03599c1dadbec46384091f9b55f9ee6a808ba55b'
PRIOR='3361db891c9001ce9ebe701b3cbadd3e32b611f975d6314abda72e7810f7e489'
PRIOR_AUDIT='ecf27f70cc9b56dab4b10ef6ede485ecbc960632d92b3fcfaa6598ebca41fbed'
PAIR_MODES={0:((-1,1),(0,0),(1,-1)),1:((0,1),(1,0)),2:((1,1),)}
CUBIC={0:[(0,1),(1,0),(2,-1)],1:[(1,1),(2,0)],2:[(2,1)]}
N=125
WORK_SITES=[13,12]
PART='3d13df6cfa8b60581a827356a392db0b024a0f7ac326f0bb627fa2874ec40178'
STENCIL='b4e23aaeb1c7c2bedee510da6f260bda833004fb6a23baeb453b1401ccab6a1b'
PAIRS='0880ed896919c9eebd73a0dd1127c22e7c1c646915ba9ca1980d4aa0aa9cbd0f'
TAG='combined:7:section'
KEY=[0,27,[0,1,2,5,6,8,9,11,12]]
COMPLETE={'combined:3:direct','combined:3:section','combined:5:direct','combined:5:section','combined:7:direct'}


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    r1=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    r2=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',r1['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',r2['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert base['column_ids']==neg['column_ids'] and neg['all_Laurent_order_minus_one_coordinates_complete']
    assert neg==E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',CHART)
    dom=E.hash_check('p05_full32_cartan_85_joint_parameterization-20261204.json',K.PARAM)
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_133_leading_final-20261204.json',CARRY)
    audit=E.hash_check('p05_full32_cartan_cumulative_85_117_133_leading_final_audit-20261204.json',AUDIT)
    assert audit['receipt']==CARRY and audit['rows']==len(carry['rows'])==2 and carry['leading_layer_complete']
    assert not carry['gate_decided'] and audit['homogeneous_directions']==123
    ids=list(map(tuple,carry['column_ids']))
    actual=[(v['count'],v['radical_lambda_degree'],j) for v in dom['literal_regular_blocks']
            for j in range(v['plus_free'])]+[('pole',0),('pole',1)]
    assert ids==actual==list(map(tuple,base['column_ids'])) and len(ids)==len(set(ids))==N
    oldfit=carry['linear_comparison']
    assert oldfit['rank']==oldfit['augmented_rank']==2 and len(oldfit['homogeneous_kernel_sparse'])==123
    sites={i:r['target_coordinate'] for i,r in enumerate(neg['rows']) if r['target_coordinate'][0]==3}
    dims={r:K.dim(4,3,r) for r in range(4)}
    assert dims=={0:(7,0),1:(11,0),2:(6,0),3:(0,0)}
    assert len(sites)==24 and Counter(site[1] for site in sites.values())=={0:7,1:11,2:6}
    assert all(b['independent_rows']==dims[b['lambda_radical_degree']][0]
               for b in neg['completed_blocks'] if b['total_count']==3)
    predecessor=E.hash_check('p05_full32_cartan_cumulative_85_117_suffix-20261204.json',QLIT)
    assert predecessor['domain_receipt']==K.PARAM and predecessor['base_receipt']==H.BASE
    archived_banks=E.hash_check('p05_full32_cartan_cumulative_85_117_final3-20261204.json',ORDERED)['ordered_count9_banks']
    assert archived_banks['1'][1]['sha256']=='31f75d17a7f1b87c2534e9a22cea9b1bad54f83f56c234f8c94be890557ce312'
    assert archived_banks['2'][1]['sha256']=='9992dd7e4ef7182424945d39c85875e511c8d92ddc96f222a23fb35ce8e6de38'
    prior=E.hash_check('p05_full32_cartan_cumulative_85_117_133_negative_finish13-20261204.json',PRIOR)
    audit_prior=E.hash_check('p05_full32_cartan_cumulative_85_117_133_negative_finish13_audit-20261204.json',PRIOR_AUDIT)
    assert prior['carry_receipt']==CARRY and prior['rows'][:2]==carry['rows']
    assert len(prior['rows'])==22 and [r['chart_row_index'] for r in prior['rows'][2:]]==[15,22,21,20,25,17,16,18,23,24,19,0,8,3,2,5,9,14,4,1]
    assert audit_prior['receipt']==PRIOR and audit_prior['homogeneous_directions']==103
    assert audit_prior['rank']==audit_prior['augmented_rank']==22 and not prior['gate_decided']
    assert prior['column_ids']==carry['column_ids'] and not prior['remaining_priced_archive_sites']
    oldfit=prior['linear_comparison']
    assert len(oldfit['homogeneous_kernel_sparse'])==103
    candidates=prior['remaining_minus_one_sites']
    assert candidates==list(range(10,14))
    assert all(not prior['pricing_by_site'][str(i)]['reusable_pair'] for i in candidates)
    def cost_key(i):
        meta=prior['pricing_by_site'][str(i)]
        minus,zero,plus=meta['outer_support_minus_zero_plus']
        return (int(minus!=0),plus,zero,meta['exact_outer_work'],i)
    assert sorted(candidates,key=cost_key)[:2]==WORK_SITES
    assert prior['unarchived_site_selection']['selected']==0
    assert audit_prior['partial_site']==13 and audit_prior['partial_physical_component']==TAG
    assert prior['measured_blocker']==[[['literal full-field leading read',13,TAG,6937,KEY],
                                        15000000,2,15000000]]
    assert prior['reusable_partial_work']['sha256']==PART and prior['row_artifacts']['13']['sha256']==STENCIL
    assert prior['new_pair_checkpoints']['13']['sha256']==PAIRS
    mt=A.LiveMeter()
    doc=dict(schema='p05-cumulative-85-117-133-minus-one-unarchived-read13-v1',roots=[85,117,133],
        polynomial='A^3-80 A^2+1536 A',operator_modes_order_negative_of_index=True,
        full_original_domain=K.PARAM,domain_coordinates=125,column_ids=ids,base_receipt=H.BASE,
        chart_receipt=CHART,chart_reuse='genuine count-three coordinate masks only',
        pair_stencil_receipt=QLIT,source_order_binding=ORDERED,
        carry_receipt=CARRY,carry_audit=AUDIT,order=-1,
        continuation_receipt=PRIOR,continuation_audit=PRIOR_AUDIT,sequential_attempt_scope=WORK_SITES,
        unarchived_site_selection=prior['unarchived_site_selection'],
        unarchived_physical_resume=dict(site=13,partial_receipt=PART,local_pair_receipt=PAIRS,
            stencil_receipt=STENCIL,label=TAG,native_len=10130,cursor=6937,first_unread=KEY,
            first_unread_coefficient='164',accumulator_width=55,
            completed_pair_terms=6,completed_cubic_factors=6,completed_reads=sorted(COMPLETE)),
        ordered_pair_modes=PAIR_MODES,new_pair_checkpoints={int(k):v for k,v in prior['new_pair_checkpoints'].items()},
        prior_recovery_accounting=prior['prior_recovery_accounting'],current_site_work={},
        target_blocks={r:b for r,b in dims.items()},genuine_target_sites=sites,
        cubic_grouped_after_pair=CUBIC,quadratic_pairs_by_order={0:1,1:2},linear_order_zero_outer_mode=1,
        no_smaller_pencil_constraints=True,rows=prior['rows'].copy(),
        row_artifacts={int(k):v for k,v in prior['row_artifacts'].items()},
        pricing_by_site=prior['pricing_by_site'].copy(),
        linear_comparison=oldfit,gate_decided=False)
    state=None
    def ck():
        K.commit(a.out,doc|dict(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                    elapsed=monotonic()-start,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    ck()
    def load(meta):
        b=(P/meta['file']).read_bytes()
        assert sha256(b).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(b))
    @lru_cache(maxsize=32768)
    def reflect(u,m):
        t,sg=J.EV.signed_complement(m)
        assert J.EV.signed_complement(t)==(m,sg)
        return t,sg*(-1)**u.bit_count()
    def copy_add(*vals):
        out={}
        for v in vals:
            accum(out,1,v)
        return out
    try:
        def decode(data):
            v={tuple(k):F(x) for k,x in data}
            assert len(v)==len(data) and all(v.values())
            return v
        plan=prior['scheduled_archived_pair_sites']
        assert set(plan).isdisjoint(candidates) and len(plan)==11
        doc['scheduled_archived_pair_sites']=plan
        doc['selection_rule']=prior['selection_rule']
        seed=load(prior['reusable_partial_work'])
        st=load(prior['row_artifacts']['13'])
        pp13=load(prior['new_pair_checkpoints']['13'])
        assert seed['site']==st['site']==pp13['site']==sites[13] and seed['index']==st['index']==pp13['index']==13
        assert seed['local_pair_prefix_receipt']==st['local_pair_prefix_receipt']==prior['new_pair_checkpoints']['13']
        assert pp13['outer']==st['outer']==seed['outer'] and pp13['pair_terms']==st['pair_terms'] and pp13['pair']==st['pair']
        assert len(pp13['pair_terms']['-1,1'])==320
        native13=seed['stencil_parts']
        assert len(native13)==12
        for tag,v in native13.items():
            group,idx=tag.split(':')
            assert v['cursor']==len(v['entries']) and v['accumulator']==st[f'{group}_terms'][idx]
        assert set(seed['physical'])==COMPLETE and set(seed['physical_progress'])=={TAG}
        saved=seed['physical_progress'][TAG]
        assert (len(saved['entries']),saved['cursor'],len(saved['partial']))==(10130,6937,55)
        assert saved['entries'][6937]==[KEY,'164']
        q=X.compiler(mt)
        E.hash_check('p05_full32_cartan_pinned_theta_eigenlifts-20261204.json',E.EIGEN)
        mt.part='load_exact_archived_heads_no_rebuild'
        bank5=LC.bank(r4)
        b5=[v for r0,cols in sorted(bank5.items()) for v in cols]
        ids5=[(5,r0,j) for r0,cols in sorted(bank5.items()) for j in range(len(cols))]
        b7=[]
        ids7=[]
        for r,n in enumerate((15,28,12)):
            cols=load(base['source_basis_checkpoints'][f'count7_r{r}'])['columns']
            assert len(cols)==n
            ids7.extend((7,r,j) for j in range(n))
            b7.extend({(rr,u,tuple(m)):F(x) for (rr,u,m),x in col} for col in cols)
        assert len(b5)==34 and len(b7)==55
        p0=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        _,p3,_=J.poles()
        w,bind=C.stored_wave()
        assert bind==base['actual_physical_binding']==carry['actual_source_binding']['wave']
        aux=[L.lin(v,p3) for v in p0['exact_negative_parameter_kernel']]+[w]
        banks={3:aux,5:b5,7:b7}
        doc['actual_source_binding']=dict(wave=bind,pole_receipt=K.POLE,signed_volume=E.EIGEN,
                    ordered_count7_heads=base['source_basis_checkpoints'])
        groups=defaultdict(list)
        for n,cols in banks.items():
            for j,v in enumerate(cols):
                mt.inc(len(v))
                assert all(r+16-len(m)==n for r,u,m in v)
                for r in {r for r,u,m in v}:
                    groups[n,r].append(j)
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        readers={}
        def section(n,r,u,m):
            w=tuple(x-y for x,y in zip(cl.sum_weight(m),L.weights[u]))
            h=hh.get((r,w),{})
            if not h or not groups[n,r]:
                return [F(0)]*len(banks[n])
            if (n,r) not in readers:
                readers[n,r]=A.CheckedReader(nodes,[banks[n][j] for j in groups[n,r]],mt)
            vv=readers[n,r].ev(h,u,m,r)
            out=[F(0)]*len(banks[n])
            for j,x in zip(groups[n,r],vv):
                out[j]=x
            return out
        def sparse_read(n,kind,v,label):
            native=list(v.items())
            acc=[F(0)]*len(banks[n])
            tag=f'{label}:{n}:{kind}'
            off=0
            if state['index']==13:
                if tag in COMPLETE:
                    return list(map(F,state['physical'][tag]))
                if tag==TAG:
                    def entry(k,x):
                        r,u,m=k
                        return (r,u,tuple(m)),F(x)
                    ordered=[entry(k,x) for k,x in saved['entries']]
                    assert len(ordered)==len(v) and dict(ordered)==v
                    native=ordered
                    off=saved['cursor']
                    acc=list(map(F,saved['partial']))
                    doc['unarchived_physical_resume']['literal_input_map_equal']=True
            record=dict(entries=[[k,str(x)] for k,x in native],cursor=off,partial=acc)
            state['physical_progress'][tag]=record
            for i,((r,u,m),x) in enumerate(native[off:],off):
                mt.stage=('literal full-field leading read',state['index'],tag,i,(r,u,m))
                vals=section(n,r,u,m) if kind=='section' else [b.get((r,u,m),0) for b in banks[n]]
                mt.inc(len(vals))
                for j,y in enumerate(vals):
                    if y:
                        acc[j]+=x*y
                record['cursor']=i+1
            state['physical_progress'].pop(tag)
            state['physical'][tag]=list(map(str,acc))
            return acc
        loaded={}
        def head9(data,label):
            out={}
            mt.part='literal_ordered_count9_restrictions'
            for rr in (1,2):
                fm,om=archived_banks[str(rr)]
                if rr not in loaded:
                    mt.stage=('bind and index saved ordered bank',rr)
                    o=load(om)
                    fc=load(fm)['columns']
                    assert o['column_ids']==[[9,rr,j] for j in range(17)] and o['fixed_bank_receipt']==fm['sha256']
                    if rr==1:
                        assert o['normalization']=='G(w)'
                    basis=list(map(lambda v:list(map(F,v)),o['columns']))
                    assert len(basis)==17 and all(len(v)==len(fc) for v in basis)
                    idx=Y.R.FB.index_bank([{(u,tuple(m)):F(x) for (r,u,m),x in col} for col in fc],mt)
                    loaded[rr]=len(fc),idx,basis
                width,idx,basis=loaded[rr]
                native=[(k,x) for k,x in data.items() if k[0]==rr]
                vals=[F(0)]*width
                tag=f'{label}:fixed9r{rr}'
                record=dict(entries=[(k,str(x)) for k,x in native],cursor=0,partial=vals)
                state['physical_progress'][tag]=record
                for j,((r,u,m),x) in enumerate(native):
                    mt.stage=('literal full-field fixed count9 read',state['index'],tag,j,(r,u,m))
                    terms=idx.get((u,m),())
                    mt.inc(len(terms))
                    for k,y in terms:
                        vals[k]+=x*y
                    record['cursor']=j+1
                state['physical_progress'].pop(tag)
                state['physical'][tag]=list(map(str,vals))
                out.update({(9,rr,j):dot(v,vals) for j,v in enumerate(basis)})
            return out

        def functional(maps,label):
            plain={}
            for U in maps:
                accum(plain,1,U)
            T=defaultdict(dict)
            R=defaultdict(dict)
            for (r,u,m),x in plain.items():
                n=r+16-m.bit_count()
                put(T[n],(r,u,m),x)
                put(R[n],(r,u,m),x)
                mm,sg=reflect(u,m)
                put(R[r+16-mm.bit_count()],(r,u,mm),-sg*x)
            want={}
            def cov(n,table,section):
                k=n+2*section
                res={}
                for (r,u,m),x in copy_add(V.pre_d(table.get(k,{}),0),
                                            V.pre_d(table.get(k+2,{}),1)).items():
                    rr=r-2*section
                    assert rr+16-len(m)==n
                    if rr>=0:
                        put(res,(rr,u,m),x)
                return res
            for n in (3,5,7,9):
                for sec in (0,1):
                    v=cov(n,R,sec)
                    if n==9:
                        v={k:x for k,x in v.items() if k[0]==2}
                        v.update({k:x for k,x in cov(n,T,sec).items() if k[0]==1})
                        if sec:
                            assert not v
                        else:
                            assert v=={k:x for k,x in V.pre_d(T.get(9,{}),0).items() if k[0] in (1,2)}
                            ninth=v
                    else:
                        want[n,sec]=v
            v={}
            mt.part='full_source_and_physical_wave_contractions'
            for n in (3,5,7):
                d=sparse_read(n,'direct',want[n,0],label)
                h=sparse_read(n,'section',want[n,1],label)
                v[n]=[x-y for x,y in zip(d,h)]
            heads=dict(zip(ids5,v[5]))
            heads.update(zip(ids7,v[7]))
            heads.update({('pole',j):-v[3][j] for j in (0,1)})
            heads.update(head9(ninth,label))
            assert set(heads)==set(ids)
            return [heads[k] for k in ids]+[v[3][2]]

        def packed(v):
            return dict(nonzero_left=[(k,str(x)) for k,x in zip(ids,v) if x],target=str(v[-1]))
        matrix=[]
        for row in prior['rows']:
            v=decode(row['nonzero_left'])
            matrix.append([v.get(k,F(0)) for k in ids]+[F(row['target'])])
        assert all(dot(list(map(F,oldfit['particular'])),v[:-1])==v[-1] for v in matrix)
        for v0 in oldfit['homogeneous_kernel_sparse']:
            j=decode(v0)
            h=[j.get(k,F(0)) for k in ids]
            assert not any(dot(h,v[:-1]) for v in matrix)
        for i in WORK_SITES:
            if mt.work>=S.CAP:
                break
            site=sites[i]
            n,r,u,m=site
            state=dict(index=i,site=site,stencil_parts={},physical_progress={},physical={})
            start_site=mt.work
            if i==13:
                state['outer']=seed['outer']
                state['local_pair_prefix_receipt']=prior['new_pair_checkpoints']['13']
                state['stencil_parts']={k:v | {'accumulator':decode(v['accumulator'])} for k,v in native13.items()}
                state['physical']=seed['physical'].copy()
                U={int(k):decode(v) for k,v in st['combined_by_input_order'].items()}
                assert set(U)==set(CUBIC)
                doc['current_site_work'][i]=dict(selected_outer_work=0,literal_pair_work=0,
                    literal_cubic_work=0,pair_support=[len(pp13['pair'][str(j)]) for j in range(3)],zero_outer_modes=[])
            else:
                assert i==12 and doc['rows'][-1]['chart_row_index']==13
                mt.part='selected_outer_materialization'
                mask=sum(1<<j for j in m)
                support=prior['pricing_by_site']['12']['outer_support_minus_zero_plus']
                assert support==[4,54,107]
                outer={}
                for j in (-1,0,1):
                    mt.stage=('materialize selected outer covector',i,j,site)
                    outer[j]=q(n,r,u,mask,j)
                    assert len(outer[j])==support[j+1]
                state['outer']={j:mpack(v) for j,v in outer.items()}
                outer_cost=mt.work-start_site
                mt.part='literal_missing_pair_prefixes'
                def compose(native,mid,mode,name):
                    out={}
                    entries=list(native.items())
                    st=dict(entries=[[k,str(x)] for k,x in entries],cursor=0,accumulator=out)
                    state['stencil_parts'][name]=st
                    for z,((rr,uu,mm),x) in enumerate(entries):
                        mt.stage=('literal ordered inner term',i,name,z,(rr,uu,mm))
                        b=q(mid,rr,uu,mm,mode)
                        mt.inc(len(b))
                        accum(out,x,b)
                        st['cursor']=z+1
                    assert all(rr+16-mm.bit_count()==mid+2*mode for rr,uu,mm in out)
                    return out
                terms={}
                pair={}
                for lhs,words in PAIR_MODES.items():
                    reads=[]
                    for outer_mode,inner_mode in words:
                        name=f'{outer_mode},{inner_mode}'
                        terms[name]=compose(outer[outer_mode],n+2*outer_mode,inner_mode,'pair:'+name)
                        reads.append(terms[name])
                    pair[lhs]=copy_add(*reads)
                price_actual=dict(selected_outer_work=outer_cost,literal_pair_work=mt.work-start_site-outer_cost,
                    pair_support=[len(pair[j]) for j in range(3)],zero_outer_modes=[])
                pp=a.out.with_name(a.out.stem+f'-site{i}-pairs.json.gz')
                pmeta=gzwrite(pp,dict(site=site,index=i,outer=state['outer'],
                    ordered_modes=PAIR_MODES,pair_terms={k:mpack(v) for k,v in terms.items()},
                    pair={k:mpack(v) for k,v in pair.items()},
                    native_pair_entries={k:[[at,str(x)] for at,x in v.items()] for k,v in pair.items()},
                    inherited_pair=None))
                doc['new_pair_checkpoints'][i]=pmeta
                P0,Q0,Q1=(pair[j] for j in range(3))
                state['outer']={j:mpack(v) for j,v in outer.items()}
                state['local_pair_prefix_receipt']=pmeta
                doc['current_site_work'][i]=price_actual
                start_cubic=mt.work
                ck()
                mt.part='literal_cubic_from_local_pair_prefixes'
                cterms={}
                cv={}
                for v,comb in CUBIC.items():
                    coll=[]
                    for pw,mode in comb:
                        name=f'{pw};{mode}'
                        cterms[name]=compose(pair[pw],n+2*pw,mode,'triple:'+name)
                        coll.append(cterms[name])
                    cv[v]=copy_add(*coll)
                    assert all(rr+16-mm.bit_count()==5+2*v for rr,uu,mm in cv[v])
                U={v:cp.copy() for v,cp in cv.items()}
                accum(U[0],-80,Q0)
                accum(U[1],-80,Q1)
                accum(U[0],1536,outer[1])
                price_actual.update(literal_cubic_work=mt.work-start_cubic,combined_support=[len(U[v]) for v in range(3)])
                sp=a.out.with_name(a.out.stem+f'-site{i}-stencils.json.gz')
                doc['row_artifacts'][i]=gzwrite(sp,dict(site=site,index=i,outer=state['outer'],
                    pair_terms={k:mpack(v) for k,v in terms.items()},pair={k:mpack(v) for k,v in pair.items()},
                    local_pair_prefix_receipt=pmeta,triple_terms={k:mpack(v) for k,v in cterms.items()},
                    cubic_by_input_order={k:mpack(v) for k,v in cv.items()},linear_input_order_zero=mpack(outer[1]),
                    combined_by_input_order={k:mpack(v) for k,v in U.items()}))
                ck()
            out=functional(tuple(U.values()),'combined')
            matrix.append(out)
            doc['rows'].append(dict(chart_row_index=i,target_coordinate=site,order=-1,
                **packed(out),component_vectors=state['physical'],incremental_work=mt.work-start_site))
            doc['linear_comparison']=K.kernel_ids(matrix,ids)
            k0,k1=rank([r[:-1] for r in matrix]),rank(matrix)
            comp=doc['linear_comparison']
            assert (k0,k1)==(comp['rank'],comp['augmented_rank'])
            state=None
            if k0!=k1:
                trans={j:{i:r[j] for i,r in enumerate(matrix) if r[j]} for j in range(N)}
                _,ker=cl.exact_kernel(trans,len(matrix))
                y=[r[-1] for r in matrix]
                d=next(v for v in ker if dot(v,y))
                assert not any(dot(d,[r[j] for r in matrix]) for j in range(N))
                doc.update(gate_decided=True,separator=dict(weights=list(map(str,d)),target=str(dot(d,y)),
                                         all_125_columns_checked=True))
            else:
                x=list(map(F,comp['particular']))
                assert all(dot(x,v[:-1])==v[-1] for v in matrix)
            ck()
            if doc['gate_decided']:
                break
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        if state is not None:
            for v in state['stencil_parts'].values():
                v['accumulator']=mpack(v['accumulator'])
            for v in state['physical_progress'].values():
                v['partial']=list(map(str,v['partial']))
            doc['reusable_partial_work']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),state)
    finally:
        read=[r['chart_row_index'] for r in doc['rows'][2:]]
        doc['remaining_priced_archive_sites']=[i for i in doc.get('scheduled_archived_pair_sites',[]) if i not in read]
        doc['remaining_minus_one_sites']=[i for i in sites if i not in read]
        doc['remaining_minus_one_by_radical_degree']={
            r:[i for i in doc['remaining_minus_one_sites'] if sites[i][1]==r] for r in range(3)}
        if 13 in read and not doc['gate_decided']:
            next_site=min(doc['remaining_minus_one_sites'],key=cost_key)
            doc['next_site_outer_screen']=dict(site=next_site,heuristic_key=cost_key(next_site),
                saved_outer_pricing=prior['pricing_by_site'][str(next_site)],
                not_materialized=next_site not in doc['current_site_work'])
        ck()


if __name__=='__main__':
    main()
