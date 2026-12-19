#!/usr/bin/env python3
"""Resume only the second and final site of the three-root leading block."""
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

import p05_full32_cartan_cumulative_85_117_suffix as X
from p05_full32_cartan_85_joint_low_augmentation_audit import rank

K,V,LC,P,E,S,C,W,L,J,M,cl,A,H=X.K,X.V,X.LC,X.P,X.E,X.S,X.C,X.W,X.L,X.J,X.M,X.cl,X.A,X.H
put,accum,mpack,gzwrite=X.put,X.accum,X.mpack,X.gzwrite
CHART='ad6f8406639d37ff88885fc34bd551822d24311c26c8bef67f4a38d46060e71a'
CARRY='8abc9ddcb86f7afd5fa1fe79589eeae168a769c43df751a595aea440c8c6dd92'
AUDIT='9a55422d7bc5819eff9c0d486766ba8cfdb3ce8eb38100912c1596fcd2c438de'
PART='b9fcf40c07b655c7a424a47a2b255b10b6c640dea2bcdef06a91876c67cba187'
REUSE={'0,1','0,1,1','1,0','1,0,1','1,1'}
WORDS=((0,1,1),(1,0,1),(1,1,0),(1,1,1))
N=125


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    leading=E.hash_check('p05_full32_cartan_cumulative_85_117_leading-20261204.json',CHART)
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',H.BASE)
    r1=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    r2=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',r1['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',r2['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert leading['domain_receipt']==K.PARAM and leading['base_receipt']==H.BASE
    dom=E.hash_check('p05_full32_cartan_85_joint_parameterization-20261204.json',K.PARAM)
    ids=list(map(tuple,base['column_ids']))
    actual=[(v['count'],v['radical_lambda_degree'],j) for v in dom['literal_regular_blocks']
            for j in range(v['plus_free'])]+[('pole',0),('pole',1)]
    assert ids==actual==list(map(tuple,leading['column_ids'])) and len(ids)==len(set(ids))==N
    assert K.dim(4,1,0)==(2,0) and K.dim(4,1,1)==(0,0)
    # Counts are nonnegative and n=5+2v. At v=-3, n=-1 has no coordinate.
    assert 5+2*(-3)==-1
    sites=[(1,r,u,tuple(w)) for r,u,w in leading['leading_evaluation_sites']]
    ev=[list(map(F,v)) for v in leading['leading_evaluation_matrix']]
    assert len(sites)==len(set(sites))==rank(ev)==2
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_133_leading_resume-20261204.json',CARRY)
    audit=E.hash_check('p05_full32_cartan_cumulative_85_117_133_leading_resume_audit-20261204.json',AUDIT)
    assert audit['receipt']==CARRY and audit['rows']==len(carry['rows'])==1
    assert not carry['gate_decided'] and carry['reusable_partial_work']['sha256']==PART
    assert carry['metered_total']==15000000
    assert carry['measured_blocker']==[[['literal ordered inner term',1,'1,1,0',1284,[0,67,65444]],
                                        15000000,1,15000000]]
    assert [list(k) for k in ids]==carry['column_ids'] and audit['homogeneous_directions']==124
    assert carry['rows'][0]['target']=='-1206710769935741091840'
    assert carry['rows'][0]['index']==0
    assert carry['target']['sites']==[[1,r,u,list(w)] for _,r,u,w in sites]
    mt=A.LiveMeter()
    doc=dict(schema='p05-cumulative-85-117-133-leading-final-site-v1',roots=[85,117,133],
        polynomial='A^3-80 A^2+1536 A',operator_modes_order_negative_of_index=True,
        full_original_domain=K.PARAM,domain_coordinates=125,column_ids=ids,base_receipt=H.BASE,
        chart_receipt=CHART,chart_reuse='coordinate masks and evaluation matrix only',
        carry_receipt=CARRY,carry_audit=AUDIT,partial_ancestor=PART,
        target=dict(order=-2,count=1,r=0,dimension=2,sites=sites,
                    evaluation_matrix=leading['leading_evaluation_matrix']),
        lower_layer=dict(order=-3,count=-1,absent_by_grade=True,all_input_equations_regular=True),
        operator_terms=dict(cubic=[list(w) for w in WORDS],quadratic=[[1,1]],linear=[]),
        starting_constraints=0,no_smaller_pencil_rows_or_affine_constraints=True,
        rows=carry['rows'].copy(),gate_decided=False,leading_layer_complete=False,
        row_artifacts={int(k):v for k,v in carry['row_artifacts'].items()},
        pricing_by_site={0:carry['pricing_by_site']['0']},
        inherited_homogeneous_directions=124,linear_comparison=carry['linear_comparison'])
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
        archived=load(carry['reusable_partial_work'])
        assert archived['index']==1 and archived['site']==carry['target']['sites'][1]
        assert not archived['physical_progress'] and not archived['physical']
        saved=archived['stencil_parts']
        assert set(saved)==REUSE|{'1,1,0'}
        assert all(saved[k]['cursor']==len(saved[k]['entries']) for k in REUSE)
        raw=saved['1,1,0']
        assert audit['native_cursor']==raw['cursor']==1284
        assert audit['native_term_count']==len(raw['entries'])==1319
        assert raw['entries'][1284]==[[0,67,65444],'-1']
        assert audit['partial_covector_terms']==len(raw['accumulator'])==1708
        def decode(data):
            v={tuple(k):F(x) for k,x in data}
            assert len(v)==len(data) and all(v.values())
            return v
        for k in ('0,1,1','1,0,1','1,1,0'):
            assert decode(saved[k]['entries'])==decode(saved[k[:3]]['accumulator'])
        assert decode(saved['1,0']['entries'])==decode(saved['1,1']['entries'])
        doc['native_resume_certificate']=dict(ancestor=PART,label='1,1,0',native_len=1319,cursor=1284,
            site=sites[1],first_unread=[0,67,65444],coefficient='-1',accumulator_nnz=1708,
            completed_factors_reused=sorted(REUSE),prefix_coefficient_map_equal=True)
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
        assert bind==base['actual_physical_binding']==leading['actual_physical_binding']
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
            st=dict(entries=[[k,str(x)] for k,x in native],cursor=0,partial=acc)
            state['physical_progress'][tag]=st
            for i,((r,u,m),x) in enumerate(native):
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
            # Check unavailable heads structurally after folding; no guessed zero.
            for n in (3,5,7,9):
                for sec in (0,1):
                    v=cov(n,R,sec)
                    if n==9:
                        v={k:x for k,x in v.items() if k[0]==2}
                        v.update({k:x for k,x in cov(n,T,sec).items() if k[0]==1})
                        if v:
                            raise S.Bound(('leading count-nine head map unexpectedly required',label,sec,len(v)))
                    else:
                        want[n,sec]=v
            mt.part='full_source_and_physical_wave_contractions'
            v={}
            for n in (3,5,7):
                d=sparse_read(n,'direct',want[n,0],label)
                h=sparse_read(n,'section',want[n,1],label)
                v[n]=[x-y for x,y in zip(d,h)]
            heads=dict(zip(ids5,v[5]))
            heads.update(zip(ids7,v[7]))
            heads.update({('pole',j):-v[3][j] for j in (0,1)})
            assert len(heads)==91 and {k for k in ids if k not in heads}=={k for k in ids if k[0]==9}
            return [heads.get(k,F(0)) for k in ids]+[v[3][2]]
        def packed(v):
            return dict(nonzero_left=[(k,str(x)) for k,x in zip(ids,v) if x],target=str(v[-1]))
        q=X.compiler(mt)
        row=carry['rows'][0]
        v=decode(row['nonzero_left'])
        matrix=[[v.get(k,F(0)) for k in ids]+[F(row['target'])]]
        assert dot(list(map(F,carry['linear_comparison']['particular'])),matrix[0][:-1])==matrix[0][-1]
        for v0 in carry['linear_comparison']['homogeneous_kernel_sparse']:
            j=decode(v0)
            assert not dot([j.get(k,F(0)) for k in ids],matrix[0][:-1])
        for i,site in enumerate(sites[1:],1):
            n,r,u,m=site
            word=sum(1<<j for j in m)
            state=dict(index=i,site=site,stencil_parts={},physical_progress={},physical={})
            mt.part='literal_prefix_pricing_and_composition'
            start_site=mt.work
            depth={}
            prefix={}
            for mode in (0,1):
                mt.stage=('bind genuine outer stencil',i,mode,site)
                if i==1:
                    prefix[mode,]=decode(saved['0,1' if mode==0 else '1,1']['entries'])
                else:
                    prefix[mode,]=q(n,r,u,word,mode)
                depth[mode,]=n+2*mode
                assert all(rr+16-mm.bit_count()==depth[mode,] for rr,uu,mm in prefix[mode,])
            if i==1:
                doc['pricing_by_site'][i]=dict(carry['pricing_by_site']['1'],
                                               reused_archived_outer_stencils=True)
            else:
                doc['pricing_by_site'][i]=dict(target=site,first_stencil_nnz={k[0]:len(v) for k,v in prefix.items()},
                    cubic_ordered_words=len(WORDS),quadratic_prefix_reused=[1,1],
                    exact_outer_only_work=mt.work-start_site,not_a_future_cost_bound=True)
            ck()
            factors={}
            workcounts={}
            for full in WORDS:
                for j in (2,3):
                    tag=full[:j]
                    if tag in prefix:
                        continue
                    inner=tag[-1]
                    old=tag[:-1]
                    mid=depth[old]
                    d={}
                    native=list(prefix[old].items())
                    name=','.join(map(str,tag))
                    off=0
                    order=[[k,str(x)] for k,x in native]
                    if i==1 and name in saved:
                        ancestor=saved[name]
                        order,off=ancestor['entries'],ancestor['cursor']
                        assert decode(order)==prefix[old]
                        native=list(decode(order).items())
                        d=decode(ancestor['accumulator'])
                        if name in REUSE:
                            assert off==len(native)
                        else:
                            assert name=='1,1,0' and native[off]==((0,67,65444),F(-1)) and len(d)==1708
                    st=dict(entries=order,cursor=off,accumulator=d)
                    state['stencil_parts'][name]=st
                    cost=mt.work
                    for z,((rr,uu,mm),x) in enumerate(native[off:],off):
                        mt.stage=('literal ordered inner term',i,name,z,(rr,uu,mm))
                        b=q(mid,rr,uu,mm,inner)
                        mt.inc(len(b))
                        accum(d,x,b)
                        st['cursor']=z+1
                    workcounts[name]=mt.work-cost
                    depth[tag]=mid+2*inner
                    prefix[tag]=d
                    factors[name]=d
                    assert all(rr+16-mm.bit_count()==depth[tag] for rr,uu,mm in d)
            U0=copy_add(*(prefix[w] for w in WORDS[:3]))
            U1=prefix[1,1,1]
            Q=prefix[1,1]
            assert all(r+16-m.bit_count()==5 for r,u,m in U0|Q)
            assert all(r+16-m.bit_count()==7 for r,u,m in U1)
            doc['pricing_by_site'][i].update(exact_stencil_work=mt.work-start_site,
                factor_work=workcounts,final_support=[len(U0),len(U1),len(Q)])
            sp=a.out.with_name(a.out.stem+f'-site{i}-stencils.json.gz')
            doc['row_artifacts'][i]=gzwrite(sp,dict(site=site,index=i,outer={str(m):mpack(prefix[m,]) for m in (0,1)},
                factors={k:mpack(v) for k,v in factors.items()},triple_input_order0=mpack(U0),
                triple_input_order1=mpack(U1),square_input_order0=mpack(Q)))
            ck()
            triple=functional((U0,U1),'cubic')
            square=functional((Q,),'quadratic')
            out=[x-80*y for x,y in zip(triple,square)]
            matrix.append(out)
            doc['rows'].append(dict(index=i,target_coordinate=site,order=-2,**packed(out),
                cubic=packed(triple),quadratic=packed(square),linear_is_structurally_zero=True,
                component_vectors=state['physical'],incremental_work=mt.work-start_site))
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
        doc['leading_layer_complete']=len(doc['rows'])==len(sites)
        doc['remaining_leading_sites']=sites[len(doc['rows']):]
        ck()


if __name__=='__main__':
    main()
