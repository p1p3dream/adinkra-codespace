#!/usr/bin/env python3
"""Resume the physical section and ordered count-nine contractions at site 24, then site 19 within budget."""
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
PRIOR='802bd0d4536c93ab0c446e1afd7fb074f371ebcd65ec913c75666eb931d07096'
PRIOR_AUDIT='a4f0e04683ce2cc03bf54d1ac7f42935cff473878faa822a92dec80186cfbed6'
WORK_SITES=[24,19]
PART='1cd947c0f47c28958b2a6aeafba81ff00cc22170f36590eb6fc538125425faae'
STENCIL='b2cdb395b26a596f1a7bfb191b5e748cf91b61350b074805c460bc7f35b80178'
SITE24_TAG='combined:7:section'
SITE24_KEY=(0,163,(1,3,5,6,7,8,9,13,14))
SITE24_COMPLETED={'combined:3:direct':3,'combined:3:section':3,'combined:5:direct':34,
                  'combined:5:section':34,'combined:7:direct':55}
CUBIC={0:[(0,1),(1,0),(2,-1)],1:[(1,1),(2,0)],2:[(2,1)]}
N=125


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
    prior=E.hash_check('p05_full32_cartan_cumulative_85_117_133_negative_contract24-20261204.json',PRIOR)
    audit_prior=E.hash_check('p05_full32_cartan_cumulative_85_117_133_negative_contract24_audit-20261204.json',PRIOR_AUDIT)
    assert prior['carry_receipt']==CARRY and prior['rows'][:2]==carry['rows']
    assert len(prior['rows'])==11 and [r['chart_row_index'] for r in prior['rows'][2:]]==[15,22,21,20,25,17,16,18,23]
    assert audit_prior['receipt']==PRIOR and audit_prior['homogeneous_directions']==114
    assert audit_prior['rank']==audit_prior['augmented_rank']==11 and not prior['gate_decided']
    assert prior['column_ids']==carry['column_ids'] and prior['reusable_partial_work']['sha256']==PART
    assert prior['remaining_priced_archive_sites'][:2]==WORK_SITES
    key=[SITE24_KEY[0],SITE24_KEY[1],list(SITE24_KEY[2])]
    assert prior['measured_blocker']==[[['literal full-field leading read',24,SITE24_TAG,12267,key],
                                        14999999,3,15000000]]
    assert prior['row_artifacts']['24']['sha256']==STENCIL
    assert (audit_prior['partial_site'],audit_prior['partial_physical_component'],audit_prior['cursor'])==(24,SITE24_TAG,12267)
    oldfit=prior['linear_comparison']
    assert len(oldfit['homogeneous_kernel_sparse'])==114
    mt=A.LiveMeter()
    doc=dict(schema='p05-cumulative-85-117-133-minus-one-read24-v1',roots=[85,117,133],
        polynomial='A^3-80 A^2+1536 A',operator_modes_order_negative_of_index=True,
        full_original_domain=K.PARAM,domain_coordinates=125,column_ids=ids,base_receipt=H.BASE,
        chart_receipt=CHART,chart_reuse='genuine count-three coordinate masks only',
        pair_stencil_receipt=QLIT,source_order_binding=ORDERED,
        carry_receipt=CARRY,carry_audit=AUDIT,order=-1,
        continuation_receipt=PRIOR,continuation_audit=PRIOR_AUDIT,sequential_attempt_scope=WORK_SITES,
        partial_ancestor=PART,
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
        pairs={}
        for i,meta in predecessor['saved_stencils'].items():
            i=int(i)
            oldid,site=predecessor['ordered_negative_targets'][i]
            j=load(meta)
            assert j['target']==site==sites[oldid]
            P1,P2=[decode(j[f'input_valuation{k}']) for k in (0,1)]
            assert all(r+16-m.bit_count()==5 for r,u,m in P1)
            assert all(r+16-m.bit_count()==7 for r,u,m in P2)
            pairs[oldid]=(P1,P2,meta)
        assert len(pairs)==11
        q=X.compiler(mt)
        plan=prior['scheduled_archived_pair_sites']
        assert plan==[15,22,21,20,25,17,16,18,23,*WORK_SITES] and set(plan)==set(pairs)
        doc['scheduled_archived_pair_sites']=plan
        doc['selection_rule']=prior['selection_rule']
        for i in WORK_SITES:
            meta=doc['pricing_by_site'][str(i)]
            assert meta['archive']==pairs[i][2] and meta['target']==sites[i]
            assert meta['exact_pair_prefix_nnz']==[len(x) for x in pairs[i][:2]]
        seed=load(prior['reusable_partial_work'])
        native=seed['stencil_parts']
        st24=load(prior['row_artifacts']['24'])
        assert st24['site']==seed['site']==sites[24] and st24['index']==seed['index']==24
        assert seed['reused_pair_prefix_receipt']==st24['reused_pair_prefix_receipt']==pairs[24][2]
        reuse={f'pair:{j}' for j in st24['pair_terms']} | {f'triple:{j}' for j in st24['triple_terms']}
        assert set(native)==reuse and len(reuse)==9
        for tag,part in native.items():
            kind,idx=tag.split(':')
            assert part['cursor']==len(part['entries'])
            assert part['accumulator']==st24[f'{kind}_terms'][idx]
        assert set(seed['physical'])==set(SITE24_COMPLETED)
        assert all(len(seed['physical'][k])==width for k,width in SITE24_COMPLETED.items())
        assert set(seed['physical_progress'])=={SITE24_TAG}
        part=seed['physical_progress'][SITE24_TAG]
        assert part['cursor']==12267 and len(part['entries'])==16683 and len(part['partial'])==55
        assert part['entries'][12267]==[key,'-912']
        doc['physical_site24_resume_certificate']=dict(site=sites[24],index=24,ancestor=PART,
            stencil_receipt=STENCIL,label=SITE24_TAG,native_len=16683,cursor=12267,first_unread=key,
            first_unread_coefficient='-912',accumulator_width=55,completed_factors_reused=sorted(reuse),
            completed_reads_reused=sorted(SITE24_COMPLETED),no_pricing_replay=True,
            no_factor_replay=True)
        ck()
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
            if state['index']==24:
                if tag in SITE24_COMPLETED:
                    return list(map(F,state['physical'][tag]))
                assert tag==SITE24_TAG
                saved=seed['physical_progress'][tag]
                def entry(k,x):
                    r,u,m=k
                    return (r,u,tuple(m)),F(x)
                ordered=[entry(k,x) for k,x in saved['entries']]
                assert len(ordered)==len(v) and dict(ordered)==v
                native=ordered
                off=saved['cursor']
                acc=list(map(F,saved['partial']))
                assert len(acc)==len(banks[n])==55
                doc['physical_site24_resume_certificate']['literal_section_input_map_equal']=True
            st=dict(entries=[[k,str(x)] for k,x in native],cursor=off,partial=acc)
            state['physical_progress'][tag]=st
            for i,((r,u,m),x) in enumerate(native[off:],off):
                mt.stage=('literal full-field leading read',state['index'],tag,i,(r,u,m))
                vals=section(n,r,u,m) if kind=='section' else [b.get((r,u,m),0) for b in banks[n]]
                mt.inc(len(vals))
                for j,y in enumerate(vals):
                    if y:
                        acc[j]+=x*y
                st['cursor']=i+1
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
            if i==24:
                state['reused_pair_prefix_receipt']=pairs[i][2]
                state['physical']=seed['physical'].copy()
                state['stencil_parts']={k:v | {'accumulator':decode(v['accumulator'])}
                                        for k,v in native.items()}
                U={int(v):decode(data) for v,data in st24['combined_by_input_order'].items()}
                assert set(U)==set(CUBIC)
            else:
                mt.part='literal_order_minus_one_prefix_composition'
                start_site=mt.work
                state['reused_pair_prefix_receipt']=pairs[i][2]
                mt.stage=('compile only the active new site outer stencil',i,site)
                mask=sum(1<<j for j in m)
                outer={j:q(n,r,u,mask,j) for j in (-1,0,1)}
                assert [len(outer[j]) for j in (-1,0,1)]==doc['pricing_by_site'][str(i)]['outer_support_minus_zero_plus']
                def compose(native,mid,mode,name):
                    out={}
                    entries=list(native.items())
                    off=0
                    order=[[k,str(x)] for k,x in entries]
                    st=dict(entries=order,cursor=off,accumulator=out)
                    state['stencil_parts'][name]=st
                    for z,((rr,uu,mm),x) in enumerate(entries[off:],off):
                        mt.stage=('literal ordered inner term',i,name,z,(rr,uu,mm))
                        b=q(mid,rr,uu,mm,mode)
                        mt.inc(len(b))
                        accum(out,x,b)
                        st['cursor']=z+1
                    assert all(rr+16-mm.bit_count()==mid+2*mode for rr,uu,mm in out)
                    return out
                Q0,Q1,ancestor=pairs[i]
                state['reused_pair_prefix_receipt']=ancestor
                pterms={f'{om},{-om}':compose(outer[om],n+2*om,-om,f'pair:{om},{-om}') for om in (-1,0,1)}
                P0=copy_add(*pterms.values())
                pair={0:P0,1:Q0,2:Q1}
                cterms={}
                cv={}
                for v,comb in CUBIC.items():
                    coll=[]
                    for pw,mode in comb:
                        key=f'{pw};{mode}'
                        cterms[key]=compose(pair[pw],n+2*pw,mode,'triple:'+key)
                        coll.append(cterms[key])
                    cv[v]=copy_add(*coll)
                    assert all(rr+16-mm.bit_count()==5+2*v for rr,uu,mm in cv[v])
                LA=outer[1]
                U={v:b.copy() for v,b in cv.items()}
                accum(U[0],-80,Q0)
                accum(U[1],-80,Q1)
                accum(U[0],1536,LA)
                doc['pricing_by_site'][str(i)].update(exact_selected_stencil_work=mt.work-start_site,
                    pair_support=list(map(len,(P0,Q0,Q1))),combined_support=[len(U[v]) for v in range(3)])
                sp=a.out.with_name(a.out.stem+f'-site{i}-stencils.json.gz')
                doc['row_artifacts'][i]=gzwrite(sp,dict(site=site,index=i,outer={k:mpack(x) for k,x in outer.items()},
                    pair_terms={k:mpack(x) for k,x in pterms.items()},pair={k:mpack(x) for k,x in pair.items()},
                    reused_pair_prefix_receipt=ancestor,triple_terms={k:mpack(x) for k,x in cterms.items()},
                    cubic_by_input_order={k:mpack(x) for k,x in cv.items()},linear_input_order_zero=mpack(LA),
                    combined_by_input_order={k:mpack(x) for k,x in U.items()}))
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
        ck()


if __name__=='__main__':
    main()
