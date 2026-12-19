#!/usr/bin/env python3
"""Add the identity action to the fixed genuine 117-row Casimir chart."""
from argparse import ArgumentParser
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from time import monotonic
import resource

import p05_full32_cartan_85_joint_constant_r2 as A

K,V,LC,P,E,S,C,W,L,J,M,cl=A.K,A.V,A.LC,A.P,A.E,A.S,A.C,A.W,A.L,A.J,A.M,A.cl
BASE='b299d30d8c5c07bea7537cb3a5cf3d8f8c60194e8ed359301b5ed04c46d6ac85'
OP='p05_full32_cartan_even_quadratic_gate-20261204.json'
N=125


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert not a.out.exists()
    tm=monotonic()
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',BASE)
    carry=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',carry['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    bins=list(sorted(map(int,E.hash_check(OP,C.STENCIL)['exact_four_times_casimir_bins'])))
    assert bins==[85,117,133,165,189,221,253,285,357]
    assert len(base['rows'])==117 and base['rows'][:104]==carry['rows']
    ids=list(map(tuple,base['column_ids']))
    assert len(ids)==len(set(ids))==N and ids[-2:]==[('pole',0),('pole',1)]
    ix={k:i for i,k in enumerate(ids)}
    targets=[(n,r,u,tuple(m)) for row in base['rows'] for n,r,u,m in [row['target_coordinate']]]
    present=[k for k in ids if k[0] in (5,'pole')]
    assert len(present)==36 and all(n in (3,5) for n,r,u,m in targets)
    for bank in base['source_basis_checkpoints'].values():
        assert K.sha(P/bank['file'])==bank['sha256']
    price=[]
    for n,r,u,m in targets:
        yd={(r,u,sum(1<<i for i in m)):F(1)}
        f0=V.pre_d(yd,0) if n==5 else {}
        f1=V.pre_d(yd,1) if n==5 else {}
        price.append((len(f0),len(f1),sum(s>=2 for s,_,_ in f0)))
    assert sum(n==3 for n,r,u,m in targets)==24
    dual0=list(map(F,base['separator']['coefficients']))
    assert len(dual0)==len(targets)
    s0=[i for i,v in enumerate(dual0) if v]
    doc=dict(schema='p05-cartan-affine-casimir-pencil-v1',base_receipt=BASE,
             operator_receipt=C.STENCIL,eligible_4C2=bins,column_ids=ids,
             identity_zero_at_order_minus_one=True,constant_identity_support_upper=present,
             row_price=dict(schema=['d0_predecessors','d1_predecessors','d0_section_candidate_predecessors'],
                            saved_dual=[sum(price[i][j] for i in s0) for j in range(3)],
                            entire_chart=[sum(row[j] for row in price) for j in range(3)]),
             saved_dual_nonzero_weights=len(s0),identity_rows={},shifted_results={},
             base_A85_rows_not_replayed=True,
             count7_inputs_zero_by_identity_order_and_hash_bound=base['source_basis_checkpoints'])
    mt=A.LiveMeter()
    def checkpoint():
        doc.update(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                   elapsed=monotonic()-tm,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        K.commit(a.out,doc)
    checkpoint()

    try:
        bank5=LC.bank(r4)
        ids5=[(5,r,i) for r,b in sorted(bank5.items()) for i in range(len(b))]
        b5=[v for r,b in sorted(bank5.items()) for v in b]
        assert len(b5)==34 and present[:34]==ids5
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        assert base['pole_basis_receipt']==K.POLE
        # Decode the exact saved pole-kernel coefficients, not a new pole fit.
        _,pp,_=J.poles()
        tails=[L.lin(v,pp) for v in po['exact_negative_parameter_kernel']]
        w,bind=C.stored_wave()
        assert bind==base['actual_physical_binding']
        aux=tails+[w]
        n1=list(map(W.normal,aux))
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        h=K.actual_h_functionals(f,cw,orb)
        reader=A.CheckedReader(nodes,aux,mt)
        mt.part='direct_normalization_controls'
        mt.stage='three literal forward d0 controls'
        ctl={}
        for j in (0,11,28):
            mt.inc(len(b5[j])*len(K.ct.OLD_POINT))
            ctl[j]=K.ct.diff(b5[j],K.ct.OLD_POINT)
        doc['forward_d0_source_ids']=[ids5[i] for i in ctl]
        doc['confirmed_physical_binding']=bind
        row_data={}

        @lru_cache(None)
        def read_identity(i):
            n,r,u,m=targets[i]
            zero=[F(0)]*(N+1)
            if n==3:
                return zero
            mt.stage=('identity row',i)
            yd={(r,u,sum(1<<j for j in m)):F(1)}
            dx=V.pre_d(yd,0)
            dt=V.pre_d(yd,1)
            assert (len(dx),len(dt))==price[i][:2]
            assert all(q+16-len(m0)==5 for q,_,m0 in dx)
            assert all(r-1<=q<=r for q,_,_ in dx)
            hs=[F(0)]*3
            for (q,v,m0),c in dx.items():
                wt=tuple(x-y for x,y in zip(cl.sum_weight(m0),L.weights[v]))
                gy=h.get((q-2,wt),{})
                if gy:
                    assert q>=2
                    for j,x in enumerate(reader.ev(gy,v,m0,q-2)):
                        hs[j]+=c*x
            mt.inc(len(dx)*len(b5)+len(dt)*len(aux))
            for j,k in enumerate(ids5):
                z=sum(c*b5[j].get(key,0) for key,c in dx.items())
                if j in ctl:
                    assert z==ctl[j].get((r,u,m),0)
                zero[ix[k]]=z
            norms=[sum(c*v.get(key,0) for key,c in dt.items()) for v in aux]
            assert norms==[v.get((r,u,m),0) for v in n1]
            zero[N-2:N]=[hs[0]-norms[0],hs[1]-norms[1]]
            zero[N]=norms[2]-hs[2]
            return zero

        def hold(i):
            row_data[i]=read_identity(i)
            doc['identity_rows'][i]=dict(nonzero_left=[(k,str(x)) for k,x in zip(ids,row_data[i]) if x],
                                         target=str(row_data[i][-1]))
        mt.part='saved_dual_identity_support'
        for i in s0:
            hold(i)
        s=[sum(dual0[i]*row_data[i][j] for i in s0) for j in range(N+1)]
        doc['saved_dual_identity_action']=dict(nonzero_left=[(k,str(x)) for k,x in zip(ids,s) if x],
                                               target=str(s[-1]))
        doc['old_dual_shift_decisions']={b:dict(left_zero=not any(s[:-1]),
                    target=str(F(base['separator']['target'])+(85-b)*s[-1]),
                    separates=not any(s[:-1]) and bool(F(base['separator']['target'])+(85-b)*s[-1]))
                    for b in bins if b!=85}
        checkpoint()
        if all(v['separates'] for v in doc['old_dual_shift_decisions'].values()):
            return
        mt.part='remaining_literal_identity_rows'
        for i in range(len(targets)):
            if i not in row_data:
                hold(i)
        doc['full_117_identity_chart']=True
        checkpoint()

        a85=[]
        for row in base['rows']:
            z={tuple(k):F(v) for k,v in row['nonzero_left']}
            a85.append([z.get(k,F(0)) for k in ids]+[F(row['target'])])
        doc['literal_forward_checks']=dict(d0=len(ctl)*sum(n==5 for n,r,u,m in targets),
                                           d1=len(aux)*sum(n==5 for n,r,u,m in targets))
        for b,d in doc['old_dual_shift_decisions'].items():
            if d['separates']:
                continue
            mt.stage=('exact restricted pencil',b)
            panel=[[x+(85-b)*y for x,y in zip(v,row_data[i])] for i,v in enumerate(a85)]
            comp=K.kernel_ids(panel,ids)
            m=comp['rank']
            za=comp['augmented_rank']
            ans=dict(rank=m,augmented_rank=za,homogeneous_directions=N-m,
                     pencil_scalar=85-b,full_trait_scope=False)
            if m<za:
                left={j:{i:v[j] for i,v in enumerate(panel) if v[j]} for j in range(N)}
                _,ker=cl.exact_kernel(left,len(panel))
                r=next(q for q in ker if sum(c*v[-1] for c,v in zip(q,panel)))
                action=[sum(c*v[j] for c,v in zip(r,panel)) for j in range(N+1)]
                assert not any(action[:-1]) and action[-1]
                ans.update(excluded_on_pinned_trait=True,separator=dict(coefficients=r,target=str(action[-1])))
                ans['full_trait_scope']=True  # a failed necessary row certifies nonmembership
            else:
                q=list(map(F,comp['particular']))
                assert all(sum(c*x for c,x in zip(q,v))==v[-1] for v in panel)
                ans.update(excluded_on_pinned_trait=False,particular=comp['particular'])
            doc['shifted_results'][b]=ans
            checkpoint()
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
    finally:
        doc['unread_identity_rows']=[i for i in range(len(targets)) if i not in doc['identity_rows']]
        checkpoint()


if __name__=='__main__':
    main()
