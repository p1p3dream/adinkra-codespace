#!/usr/bin/env python3
"""Finish only the interrupted site-104 contraction under its original cap."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
import gzip
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

import p05_full32_cartan_cumulative_85_117_n9r1_resume as R

K,V,LC,P,E,S,C,W,L,J,M,cl,A,H=R.K,R.V,R.LC,R.P,R.E,R.S,R.C,R.W,R.L,R.J,R.M,R.cl,R.A,R.H
put,accum=M.put,M.accum
PART='2acefd560c8d1e97b0536b0cff1bac86245c4a7f912f6597a2198e9f57a66be8'
NC=125


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    tick=monotonic()
    saved=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r1_resume-20261204.json',PART)
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_n9r2_final-20261204.json',saved['carry_receipt'])
    price=E.hash_check('p05_full32_cartan_cumulative_85_117_constant-20261204.json',saved['pricing_receipt'])
    base=E.hash_check('p05_full32_cartan_85_joint_constant_r0-20261204.json',saved['base_receipt'])
    old=E.hash_check('p05_full32_cartan_85_joint_constant_r1-20261204.json',base['original_receipt'])
    prev=E.hash_check('p05_full32_cartan_85_joint_constant_r2_from_fixed_bank-20261204.json',old['original_receipt'])
    r3=E.hash_check('p05_full32_cartan_85_joint_constant_r3-20261204.json',prev['original_receipt'])
    neg=E.hash_check('p05_full32_cartan_85_joint_laurent_completion-20261204.json',r3['original_receipt'])
    r4=E.hash_check('p05_full32_cartan_85_joint_disjoint_constant-20261204.json',neg['original_receipt'])
    assert saved['rows']==carry['rows'] and len(carry['rows'])==42
    assert saved['plus_rank']==17 and saved['stacked_exact_rank']==85
    assert saved['volume_fixed_columns_certified']==119 and saved['literal_kernel_preserved_and_J2_is_I']
    ids=list(map(tuple,saved['column_ids']))
    assert len(ids)==len(set(ids))==NC and ids[-2:]==[('pole',0),('pole',1)]
    mt=A.LiveMeter()
    mt.part='inherited_same_run_cost'
    mt.stage='charge all work before interrupted site104 jet contraction'
    mt.inc(saved['metered_total'])
    assert mt.work==13_274_055
    doc=saved.copy()
    doc.update(schema='p05-cumulative-85-117-9r1-plus-site104-finish-v1',
        continued_site104_checkpoint=PART,charged_inherited_work=mt.work,
        interrupted_contraction_issue='reflection accumulator was out of scope; no row was emitted',
        return_only_missing_site104_contraction=True,no_bank_or_stencil_replay=True,
        rows=saved['rows'].copy(),site104_component_vectors={})
    def checkpoint():
        K.commit(a.out,doc | dict(metered_total=mt.work,recovery_work=mt.work-saved['metered_total'],
                  cost_by_stage=dict(mt.buckets),recovery_elapsed=monotonic()-tick,
                  recovery_peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    def load(meta):
        b=(P/meta['file']).read_bytes()
        assert sha256(b).hexdigest()==meta['sha256']
        return json.loads(gzip.decompress(b))
    checkpoint()
    try:
        p104=price['priced_sites']['104']['artifact']
        a2=load(p104)
        a01=load(saved['site104_stencils'])
        rs=load(saved['site104_restrictions'])
        site=bsite=base['rows'][104]['target_coordinate']
        assert site==a2['target']==a01['target']==rs['target']
        assert p104['sha256']==rs['valuation2_receipt']==a01['valuation2_receipt']
        U0={tuple(k):F(v) for k,v in a01['input_valuation0']}
        U1={tuple(k):F(v) for k,v in a01['input_valuation1']}
        U2={tuple(k):F(v) for k,v in a2['input_valuation2']}
        f2={(r,u,tuple(m)):F(x) for (r,u,m),x in a2['d0_pullback']}
        reflect={(r,u,tuple(m)):F(x) for (r,u,m),x in a2['reflected_count7_pullback']}
        assert all(r==0 and len(m)==9 for r,u,m in reflect)
        vals91=list(map(F,rs['ordered_9r1_read']))
        vals92=list(map(F,rs['ordered_9r2_read']))
        assert len(vals91)==len(vals92)==17
        b5=LC.bank(r4)
        c5=[v for _,bb in sorted(b5.items()) for v in bb]
        ids5=[(5,r,i) for r,bb in sorted(b5.items()) for i in range(len(bb))]
        c7=[]
        ids7=[]
        for r,n in enumerate((15,28,12)):
            b=load(saved['source_basis_checkpoints'][f'count7_r{r}'])['columns']
            cols=[{(rr,u,tuple(m)):F(x) for (rr,u,m),x in v} for v in b]
            assert len(cols)==n
            c7.extend(cols)
            ids7.extend((7,r,i) for i in range(n))
        po=E.hash_check('p05_full32_cartan_85_joint_poles-20261204.json',K.POLE)
        _,pp,_=J.poles()
        w,bind=C.stored_wave()
        assert bind==carry['actual_physical_binding']==base['actual_physical_binding']
        aux=[L.lin(z,pp) for z in po['exact_negative_parameter_kernel']]+[w]
        banks={3:aux,5:c5,7:c7}
        groups=defaultdict(list)
        for n,bank in banks.items():
            for j,v in enumerate(bank):
                for d0 in {r for r,u,m in v if r+16-len(m)==n}:
                    groups[n,d0].append(j)
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        readers={}
        def get(n,r):
            if (n,r) not in readers:
                readers[n,r]=A.CheckedReader(nodes,[banks[n][j] for j in groups[n,r]],mt)
            return readers[n,r]
        def section(vector,n):
            out=[F(0)]*len(banks[n])
            for (r,u,m),x in vector.items():
                d0=r-2
                assert d0+16-len(m)==n
                use=groups[n,d0]
                if not use:
                    continue
                wt=tuple(a-b for a,b in zip(cl.sum_weight(m),L.weights[u]))
                h=hh.get((d0,wt),{})
                if h:
                    y=get(n,d0).ev(h,u,m,d0)
                    mt.inc(len(use))
                    for j,v in zip(use,y):
                        out[j]+=v*x
            return out
        def dot_rows(vector,n):
            out=[F(0)]*len(banks[n])
            for (r,u,m),x in vector.items():
                assert r+16-len(m)==n
                use=groups[n,r]
                mt.inc(len(use))
                for j in use:
                    if v:=banks[n][j].get((r,u,m)):
                        out[j]+=v*x
            return out
        def combine(*vecs):
            z={}
            for v in vecs:
                accum(z,1,v)
            return z
        p00,p01=V.pre_d(U0,0),V.pre_d(U0,1)
        p10,p11=V.pre_d(U1,0),V.pre_d(U1,1)
        p21=V.pre_d(U2,1)
        mt.part='site104_remaining_contraction'
        data={}
        tasks=[('auxiliary_section',lambda:section(combine(p00,p11),3)),
               ('count5_section',lambda:section(combine(p10,p21),5)),
               ('count7_section',lambda:section(f2,7)),
               ('auxiliary_normal',lambda:dot_rows(p01,3)),
               ('count5_direct',lambda:dot_rows(combine(p00,p11),5)),
               ('count7_direct_including_signed_reflection',lambda:dot_rows(combine(p10,p21,reflect),7))]
        for name,action in tasks:
            mt.stage=('site104 merged tracked contraction',name)
            start=mt.work
            data[name]=action()
            doc['site104_component_vectors'][name]=dict(values=list(map(str,data[name])),
                                                      work=mt.work-start)
            checkpoint()
        out={k:a-b for k,a,b in zip(ids5,data['count5_direct'],data['count5_section'])}
        out.update({k:a-b for k,a,b in zip(ids7,data['count7_direct_including_signed_reflection'],data['count7_section'])})
        out.update({(9,1,i):x for i,x in enumerate(vals91)})
        out.update({(9,2,i):x for i,x in enumerate(vals92)})
        s,h=data['auxiliary_normal'],data['auxiliary_section']
        out.update({('pole',i):h[i]-s[i] for i in (0,1)})
        assert len(out)==NC
        sq=[out[k] for k in ids]+[s[2]-h[2]]
        def unpack(r):
            d={tuple(k):F(v) for k,v in r['nonzero_left']}
            return [d.get(k,F(0)) for k in ids]+[F(r['target'])]
        def packed(v):
            return dict(nonzero_left=[(k,str(x)) for k,x in zip(ids,v) if x],target=str(v[-1]))
        row=[x-32*y for x,y in zip(sq,unpack(base['rows'][104]))]
        doc['rows'].append(dict(target_coordinate=bsite,order=0,linear_row_index=104,
              a85_square=packed(sq),**packed(row),stencil_support=[len(U0),len(U1),len(U2)]))
        M0=[unpack(r) for r in carry['rows']]+[row]
        comp=K.kernel_ids(M0,ids)
        doc['linear_comparison']=comp
        if comp['rank']<comp['augmented_rank']:
            left={j:{i:v[j] for i,v in enumerate(M0) if v[j]} for j in range(NC)}
            _,ker=cl.exact_kernel(left,len(M0))
            z=next(v for v in ker if sum(c*x[-1] for c,x in zip(v,M0)))
            y=[sum(c*x[j] for c,x in zip(z,M0)) for j in range(NC+1)]
            assert not any(y[:-1]) and y[-1]
            doc.update(gate_decided=True,separator=dict(coefficients=z,target=str(y[-1]),
                                                        all_125_columns_checked=True))
        doc['stage']='complete_site104'
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
    finally:
        checkpoint()


if __name__=='__main__':
    main()
