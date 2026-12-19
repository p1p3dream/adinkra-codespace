#!/usr/bin/env python3
"""Resume site 58 from its exact, non-replayed cubic checkpoint."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_suffix as X
import p05_full32_cartan_cumulative_85_117_site104_finish as Y
from p05_full32_cartan_85_joint_low_augmentation_audit import rank

K,V,LC,P,E,S,C,W,L,J,M,cl,A,H=X.K,X.V,X.LC,X.P,X.E,X.S,X.C,X.W,X.L,X.J,X.M,X.cl,X.A,X.H
put,accum,mpack,gzwrite=X.put,X.accum,X.mpack,X.gzwrite
CARRY='85a3ccb28668e8a8667c4915938205b3abb4eb58f8d185334b819ae96ecf3570'
AUDIT='6aa94f2ff7b2f2ce93cd88857ebe6269527f0b5d4d9f8cfd8a3e74670369a4a3'
PAIRS='fbb0cd5df271f59374d63abe01e04ed3e8ac70d4043b89f10406b232c256ddeb'
ORDERED='9a916f9cff6f0e32bf6d342a03599c1dadbec46384091f9b55f9ee6a808ba55b'
MODES=(-1,0,1)
VALS=(-1,0,1,2,3)
CUBIC={v:[(s,v-s) for s in range(-2,3) if v-s in MODES] for v in VALS}
SITE=58
INHERITED=67
BASE_RANK=58
SEALED=[6,7,26,27,28,29,30,31,32,33,34,35,36,39,42,44,45,46,47,48,49,54,55,56,57,59,61,62,63,64,65,77]
LOW_SOURCE='31f4ebbf8c887ce9e5aced049afced1eb8f392442ff317232b0d037830eb2732'
CARRY_STEM="p05_full32_cartan_cumulative_85_117_133_constant_site77_finish"
NATIVE_STEM='p05_full32_cartan_cumulative_85_117_133_constant_site58_resume'
NATIVE='737d601ecb78f7b605226cd8b8b1f89ae56f4e4e053820914919c38dabdd7393'
NATIVE_AUDIT='b8541d0f4630d9921088f38983fdea5e34c7673589cfafeb5405bb51b541a29f'
PARTIAL='079bffca8ee24c56731f02011f92a3a22a6408755640626e7a9eb02fe1178e98'
LABEL='triple:1;0'
CURSOR=1575


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def decode(v):
    out={tuple(k):F(x) for k,x in v}
    assert len(out)==len(v) and all(out.values())
    return out


def load(meta):
    raw=(P/meta['file']).read_bytes()
    assert sha256(raw).hexdigest()==meta['sha256']
    return json.loads(gzip.decompress(raw))


def pack_native(v):
    return [(k,str(x)) for k,x in v.items()]


def add(*vals):
    out={}
    for v in vals:
        accum(out,1,v)
    return out


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    carry=E.hash_check(CARRY_STEM+'-20261204.json',CARRY)
    audit=E.hash_check(CARRY_STEM+'_audit-20261204.json',AUDIT)
    assert audit['receipt']==CARRY and audit['homogeneous_directions']==INHERITED
    assert carry['site_complete'] and not carry['gate_decided'] and carry['site_index']==77
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    ids=list(map(tuple,carry['column_ids']))
    assert ids==list(map(tuple,base['column_ids'])) and len(set(ids))==125
    assert ids[-2:]==[('pole',0),('pole',1)]
    prior=carry['linear_comparison']
    assert prior['rank']==prior['augmented_rank']==BASE_RANK
    x0=list(map(F,prior['particular']))
    def dense(v):
        t=decode(v)
        assert t.keys()<=set(ids)
        return [t.get(k,F(0)) for k in ids]
    Z=[dense(v) for v in prior['homogeneous_kernel_sparse']]
    assert len(Z)==INHERITED
    old=[dense(r['nonzero_left'])+[F(r['target'])] for r in carry['rows']]
    assert len(old)==BASE_RANK and Counter(r['order'] for r in carry['rows'])=={-2:2,-1:24,0:32}
    assert sorted(r['chart_row_index'] for r in carry['rows'] if not r['order'])==SEALED
    sq=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',PAIRS)
    assert sorted(map(int,sq['full_stencil_checkpoints']))==[6,7,55,56]
    costs={int(i):v['valuation2_stencil_nnz'] for i,v in sq['priced_sites'].items() if int(i) not in SEALED}
    assert len(costs)==27 and min(costs,key=lambda i:(costs[i],i))==SITE
    assert sorted((v,i) for i,v in costs.items())[:3]==[(1590,58),(1592,60),(1657,67)]
    i=str(SITE)
    site=base['rows'][SITE]['target_coordinate']
    n,r,u,m=site
    assert (n,r,u,len(m))==(5,2,31,13)
    source=E.hash_check('p05_full32_cartan_cumulative_85_117_mixed_resume-20261204.json',LOW_SOURCE)
    assert i not in sq['full_stencil_checkpoints']
    low_meta=source['complete_artifacts'][i]
    high_meta=sq['priced_sites'][i]['artifact']
    low,high=load(low_meta),load(high_meta)
    assert site==low['target']==high['target']==sq['priced_sites'][i]['site']
    assert low['valuation2_receipt']==high_meta['sha256']
    assert [low_meta['sha256'],high_meta['sha256']]==[
        '089406a8735765363af5d17c664a647d76d0476259791dc405655a8c027cb5ee',
        'dbae0f3fa4e7dbda242803b084a8535362c406e374309f9039c6d4bb43c4ba25']
    pairs={s:decode(z) for s,z in enumerate((low['input_valuation0'],low['input_valuation1'],high['input_valuation2']))}
    assert list(map(len,pairs.values()))==[1455,2693,costs[SITE]]==[1455,2693,1590]
    assert all(rr+16-mm.bit_count()==5+2*s for s,y in pairs.items() for rr,uu,mm in y)
    assert Counter(v for v in VALS for w in product(MODES,repeat=3) if sum(w)==v)=={-1:6,0:7,1:6,2:3,3:1}
    assert all(len([w for w in product(MODES,repeat=3) if (w[0]+w[1],w[2]) in CUBIC[v]])==
               len([w for w in product(MODES,repeat=3) if sum(w)==v]) for v in VALS)
    pre=E.hash_check(NATIVE_STEM+'-20261204.json',NATIVE)
    pre_audit=E.hash_check(NATIVE_STEM+'_audit-20261204.json',NATIVE_AUDIT)
    assert pre_audit['receipt']==NATIVE and pre['carry_receipt']==CARRY
    assert not pre['site_complete'] and pre['rows']==carry['rows'] and pre['linear_comparison']==prior
    assert pre['column_ids']==carry['column_ids'] and pre['target_coordinate']==site
    assert pre['reusable_partial_work']['sha256']==PARTIAL
    state=load(pre['reusable_partial_work'])
    assert state['index']==SITE and state['site']==site
    assert not any(state[k] for k in ('physical_progress','physical','pullbacks'))
    prior_parts=state['parts'].copy()
    r0=prior_parts[LABEL]
    assert r0['cursor']==CURSOR and len(r0['entries'])==2693
    assert r0['entries'][CURSOR]==[[2,118,28147],'8'] and len(r0['accumulator'])==14014
    assert (pre_audit['cursor'],pre_audit['label'],pre_audit['unread_in_factor'])==(CURSOR,LABEL,1118)
    done=set(pre_audit['complete_factors'])
    assert set(prior_parts)==done|{LABEL}
    traversal=[f'triple:{s};{c}' for v in (3,2,1,0,-1) for s,c in CUBIC[v]]
    assert set(traversal[:traversal.index(LABEL)])=={k for k in done if k.startswith('triple:')}
    assert traversal[traversal.index(LABEL)+1:]==pre_audit['later_factors']
    assert set(state['complete'])=={'pairs'}
    for s,v in state['complete']['pairs'].items():
        saved=decode(v)
        if int(s)>=0:
            assert saved==pairs[int(s)]
        pairs[int(s)]=saved
    assert {s:len(v) for s,v in pairs.items()}=={-2:10,-1:267,0:1455,1:2693,2:1590}
    for st in state['parts'].values():
        st['accumulator']=decode(st['accumulator'])
    mt=A.LiveMeter()
    doc=dict(schema='p05-cumulative-85-117-133-constant-site58-finish-v1',roots=[85,117,133],
        polynomial='A^3-80 A^2+1536 A',order=0,mode_sign='A Laurent order is negative mode',
        carry_receipt=CARRY,carry_audit=AUDIT,base_receipt=H.BASE,full_original_domain=K.PARAM,
        column_ids=ids,inherited_directions=INHERITED,rows=carry['rows'].copy(),linear_comparison=prior,
        site_index=SITE,target_coordinate=site,selection_rule=pre['selection_rule'],
        complete_sites_excluded=SEALED,valuation2_support_screen=costs,pair_chart_receipt=PAIRS,
        secondary_pair_receipt=LOW_SOURCE,archived_pair_support=[1455,2693,1590],
        measured_outer_support=pre['measured_outer_support'],
        archived_pairs=[low_meta,high_meta],cubic=CUBIC,source_order_binding=ORDERED,
        excluded_input_orders=[-3,-2],absence_reason=pre['absence_reason'],
        native_receipt=NATIVE,native_audit=NATIVE_AUDIT,previous_partial=pre['reusable_partial_work'],
        resume=dict(label=LABEL,index=CURSOR,first_unread=r0['entries'][CURSOR],
                    accumulator_nnz=len(r0['accumulator']),inputs_remaining=1118,
                    inherited_complete_parts=sorted(done),ordered_suffix=pre_audit['later_factors']),
        no_negative_or_pilot_replay=True,no_completed_factor_replay=True,no_repricing=True,
        no_smaller_pencil_constraints=True,work_cap=S.CAP,gate_decided=False,site_complete=False)
    def checkpoint():
        K.commit(a.out,doc|dict(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                    elapsed=monotonic()-start,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    checkpoint()

    @lru_cache(maxsize=32768)
    def reflected(u,m):
        t,sg=J.EV.signed_complement(m)
        assert J.EV.signed_complement(t)==(m,sg)
        return t,sg*(-1)**u.bit_count()

    try:
        q=X.compiler(mt)
        outer={int(s):decode(v) for s,v in state['outer'].items()}
        assert set(outer)==set(MODES)
        def compose(v,count,mode,label):
            if label in prior_parts:
                rec=state['parts'][label]
                assert decode(rec['entries'])==v and (rec['count'],rec['mode'])==(count,mode)
                offset=rec['cursor']
                y=rec['accumulator']
                if label in done:
                    assert offset==len(rec['entries'])
                    return y
                assert label==LABEL and offset==CURSOR
                native=[(tuple(k),F(x)) for k,x in rec['entries']]
            else:
                y={}
                offset=0
                native=list(v.items())
                rec=dict(count=count,mode=mode,entries=pack_native(v),cursor=0,accumulator=y)
                state['parts'][label]=rec
            for j,((rr,uu,mm),x) in enumerate(native[offset:],offset):
                mt.stage=('literal inner term',SITE,label,j,(rr,uu,mm))
                w=q(count,rr,uu,mm,mode)
                mt.inc(len(w))
                accum(y,x,w)
                rec['cursor']=j+1
            assert all(rr+16-mm.bit_count()==count+2*mode for rr,uu,mm in y)
            return y
        mt.part='remaining_ordered_cubic_inputs'
        cubic={}
        for v in (3,2,1,0,-1):
            cubic[v]=add(*(compose(pairs[s],n+2*s,c,f'triple:{s};{c}') for s,c in CUBIC[v]))
        combined={v:cubic[v].copy() for v in VALS}
        for v in VALS:
            accum(combined[v],-80,pairs.get(v,{}))
            accum(combined[v],1536,outer.get(v,{}))
        assert all(rr+16-mm.bit_count()==5+2*v for v,y in combined.items() for rr,uu,mm in y)
        state['complete'].update(cubic={v:mpack(y) for v,y in cubic.items()},
                                 combined={v:mpack(y) for v,y in combined.items()})
        checkpoint()

        mt.part='physical_bank_setup'
        E.hash_check('p05_full32_cartan_pinned_theta_eigenlifts-20261204.json',E.EIGEN)
        r1=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
        r2=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',r1['original_receipt'])
        r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',r2['original_receipt'])
        neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
        r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
        ordered=E.hash_check('p05_full32_cartan_cumulative_85_117_final3-20261204.json',ORDERED)['ordered_count9_banks']
        assert ordered['1'][1]['sha256']=='31f75d17a7f1b87c2534e9a22cea9b1bad54f83f56c234f8c94be890557ce312'
        assert ordered['2'][1]['sha256']=='9992dd7e4ef7182424945d39c85875e511c8d92ddc96f222a23fb35ce8e6de38'
        c5=LC.bank(r4)
        c7={r:load(meta)['columns'] for r in range(3)
            for meta in [base['source_basis_checkpoints'][f'count7_r{r}']]}
        p0=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        _,p3,_=J.poles()
        w,bind=C.stored_wave()
        assert bind==base['actual_physical_binding']==carry['actual_source_binding']['wave']
        banks={3:[L.lin(v,p3) for v in p0['exact_negative_parameter_kernel']]+[w],
               5:[v for rr,cols in sorted(c5.items()) for v in cols],
               7:[{(rr,u,tuple(m)):F(x) for (rr,u,m),x in col} for rr,cols in sorted(c7.items()) for col in cols]}
        bank_ids={5:[(5,rr,j) for rr,cols in sorted(c5.items()) for j in range(len(cols))],
                  7:[(7,rr,j) for rr,cols in sorted(c7.items()) for j in range(len(cols))]}
        assert list(map(len,banks.values()))==[3,34,55]
        transforms={}
        for rr in (1,2):
            fm,om=ordered[str(rr)]
            o,fix=load(om),load(fm)['columns']
            assert o['column_ids']==[[9,rr,j] for j in range(17)] and o['fixed_bank_receipt']==fm['sha256']
            if rr==1:
                assert o['normalization']=='G(w)'
            T=[list(map(F,v)) for v in o['columns']]
            assert len(T)==17 and all(len(v)==len(fix) for v in T)
            transforms[rr]=T
            banks[9,rr]=[{(r,u,tuple(m)):F(x) for (r,u,m),x in col} for col in fix]
            assert all(r==rr for b in banks[9,rr] for r,u,m in b)
        doc['actual_source_binding']=dict(wave=bind,pole_receipt=K.POLE,signed_volume=E.EIGEN,
                    count7=base['source_basis_checkpoints'],count9=ordered,count5_receipt=neg['original_receipt'],
                    count9_normalization={'1':'bare self-plus','2':'bare minus signed reflection'})
        groups=defaultdict(list)
        for key,cols in banks.items():
            cnt=key[0] if isinstance(key,tuple) else key
            for j,v in enumerate(cols):
                mt.stage=('index bank',key,j)
                mt.inc(len(v))
                assert all(r+16-len(m)==cnt for r,u,m in v)
                for rr in {rr for rr,uu,mm in v}:
                    groups[key,rr].append(j)
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        readers={}
        def section(key,r,u,m):
            w=tuple(x-y for x,y in zip(cl.sum_weight(m),L.weights[u]))
            h=hh.get((r,w),{})
            js=groups[key,r]
            if not h or not js:
                return []
            if (key,r) not in readers:
                readers[key,r]=A.CheckedReader(nodes,[banks[key][j] for j in js],mt)
            return list(zip(js,readers[key,r].ev(h,u,m,r)))
        def read(key,kind,v):
            native=list(v.items())
            acc=[F(0)]*len(banks[key])
            tag=f'{key}:{kind}'
            record=dict(entries=pack_native(v),cursor=0,partial=acc)
            state['physical_progress'][tag]=record
            for j,((rr,uu,mm),c) in enumerate(native):
                mt.stage=('literal physical contraction',SITE,tag,j,(rr,uu,mm))
                b=([(i,banks[key][i].get((rr,uu,mm),0)) for i in groups[key,rr]]
                   if kind=='direct' else section(key,rr,uu,mm))
                mt.inc(len(b))
                for i,x in b:
                    if x:
                        acc[i]+=c*x
                record['cursor']=j+1
            state['physical_progress'].pop(tag)
            state['physical'][tag]=list(map(str,acc))
            return acc

        plain=defaultdict(dict)
        fold=defaultdict(dict)
        for v,U in combined.items():
            for (rr,uu,mm),x in U.items():
                nn=5+2*v
                put(plain[nn],(rr,uu,mm),x)
                put(fold[nn],(rr,uu,mm),x)
                t,sg=reflected(uu,mm)
                put(fold[rr+16-t.bit_count()],(rr,uu,t),-sg*x)
        def pre(table,n,sec):
            k=n+2*sec
            out={}
            for (r,u,m),x in add(V.pre_d(table.get(k,{}),0),V.pre_d(table.get(k+2,{}),1)).items():
                rr=r-2*sec
                assert rr+16-len(m)==n
                if rr>=0:
                    put(out,(rr,u,m),x)
            return out
        req={}
        for key in banks:
            nn=key[0] if isinstance(key,tuple) else key
            for sec,kind in enumerate(('direct','section')):
                z=pre(plain if key==(9,1) else fold,nn,sec)
                if nn==9:
                    z={k:x for k,x in z.items() if k[0]==key[1]}
                state['pullbacks'][f'{key}:{kind}']=pack_native(z)
                req[key,kind]=z
        sp=a.out.with_name(a.out.stem+'-stencils.json.gz')
        doc['stencils']=gzwrite(sp,state|dict(parts={
            k:v|{'accumulator':mpack(v['accumulator'])} for k,v in state['parts'].items()}))
        checkpoint()
        mt.part='ordered_source_and_wave_reads'
        heads={}
        for key in banks:
            ds=read(key,'direct',req[key,'direct'])
            hs=read(key,'section',req[key,'section'])
            v=[x-y for x,y in zip(ds,hs)]
            if key==3:
                heads.update({('pole',j):-v[j] for j in (0,1)})
                target=v[2]
            elif key==5 or key==7:
                heads.update(zip(bank_ids[key],v))
            else:
                rr=key[1]
                heads.update({(9,rr,j):dot(t,v) for j,t in enumerate(transforms[rr])})
        assert set(heads)==set(ids)
        row=[heads[k] for k in ids]+[target]
        new=[dot(z,row[:-1]) for z in Z]
        residual=target-dot(x0,row[:-1])
        doc['inherited_restriction']=dict(read=list(map(str,new)),target_minus_particular=str(residual),
                                          coefficient_rank=int(any(new)),augmented_rank=int(bool(any(new) or residual)))
        panel=old+[row]
        fit=K.kernel_ids(panel,ids)
        k0,k1=rank([r[:-1] for r in panel]),rank(panel)
        assert (k0,k1)==(fit['rank'],fit['augmented_rank'])==(BASE_RANK+int(any(new)),BASE_RANK+int(bool(any(new) or residual)))
        if k0<k1:
            left={j:{i:v[j] for i,v in enumerate(panel) if v[j]} for j in range(125)}
            _,ker=cl.exact_kernel(left,len(panel))
            d=next(v for v in ker if dot(v,[r[-1] for r in panel]))
            assert all(not dot(d,[r[j] for r in panel]) for j in range(125))
            doc.update(gate_decided=True,separator=dict(weights=list(map(str,d)),
                target=str(dot(d,[r[-1] for r in panel])),all_125_columns_checked=True))
        else:
            x=list(map(F,fit['particular']))
            assert all(dot(x,r[:-1])==r[-1] for r in panel)
            kernel=[dense(v) for v in fit['homogeneous_kernel_sparse']]
            assert len(kernel)==rank(kernel)==125-k0
            assert all(not dot(z,r[:-1]) for z in kernel for r in panel)
        doc['rows'].append(dict(chart_row_index=SITE,target_coordinate=site,order=0,
            nonzero_left=[(k,str(x)) for k,x in heads.items() if x],target=str(target),
            component_vectors=state['physical']))
        doc.update(site_complete=True,linear_comparison=fit,no_positive_order_test=True,full_membership=False)
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        for v in state['parts'].values():
            v['accumulator']=mpack(v['accumulator'])
        for v in state['physical_progress'].values():
            v['partial']=list(map(str,v['partial']))
        doc['reusable_partial_work']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),state)
    finally:
        checkpoint()


if __name__=='__main__':
    main()
