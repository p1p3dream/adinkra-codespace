#!/usr/bin/env python3
"""Finish only the saved count-nine physical reads of site 32."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
import resource
from time import monotonic

from p05_full32_cartan_cumulative_85_117_133_constant_site32_finish import (
    A,C,CARRY,AUDIT,E,H,INHERITED,BASE_RANK,J,K,L,M,ORDERED,P,S,SITE,W,
    cl,decode,dot,gzwrite,load,rank,
)

NATIVE_STEM='p05_full32_cartan_cumulative_85_117_133_constant_site32_finish'
NATIVE='31cf65b9c30a1b72192f9f1a43a22625c65e2cb8db4542044030f07c5f72f18e'
NATIVE_AUDIT='f4a2b01beabef7c12fec8bb5fae30ac08444ba3a25fc7621a049d124709a0e3e'
STENCIL='4b18de1529bef20d4487672e28e962eac69009c3745a9d7fb2c98dd22c4201c6'
PARTIAL='0b1e8b5e281347b740c692f81ed12e1c2a8cdc814f8d38a5a97e7d334102997c'
LABEL='(9, 1):section'
CURSOR=2495
FIRST=[[1,21,[1,2,3,4,6,10,12,13]],'-168']
WIDTH=119
DONE={f'{n}:{k}' for n in (3,5,7) for k in ('direct','section')}|{'(9, 1):direct'}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    start=monotonic()
    old=E.hash_check(NATIVE_STEM+'-20261204.json',NATIVE)
    au=E.hash_check(NATIVE_STEM+'_audit-20261204.json',NATIVE_AUDIT)
    assert au['receipt']==NATIVE and not old['site_complete'] and not au['site_complete']
    assert old['carry_receipt']==CARRY and old['carry_audit']==AUDIT
    assert (old['stencils']['sha256'],old['reusable_partial_work']['sha256'])==(STENCIL,PARTIAL)
    st=load(old['stencils'])
    state=load(old['reusable_partial_work'])
    assert all(st[k]==state[k] for k in ('parts','complete','pullbacks','outer','site','index'))
    assert st['index']==SITE and len(st['complete']['pairs']['-2'])==3
    assert len(st['complete']['combined']['3'])==4608
    assert set(state['physical'])==DONE==set(au['completed_physical_reads'])
    assert not st['physical'] and not st['physical_progress']
    assert set(state['physical_progress'])=={LABEL}
    active=state['physical_progress'][LABEL]
    assert active['entries']==st['pullbacks'][LABEL] and active['entries'][CURSOR]==FIRST
    assert (len(active['entries']),active['cursor'],len(active['partial']))==(4289,CURSOR,WIDTH)
    assert sum(bool(F(c)) for c in active['partial'])==119
    assert (len(st['pullbacks']['(9, 1):section']),len(st['pullbacks']['(9, 2):direct']),
            len(st['pullbacks']['(9, 2):section']))==(4289,13403,0)
    ids=list(map(tuple,old['column_ids']))
    assert len(set(ids))==125 and ids[-2:]==[('pole',0),('pole',1)]
    carry=E.hash_check('p05_full32_cartan_cumulative_85_117_133_constant_site30_finish-20261204.json',CARRY)
    assert old['rows']==carry['rows'] and old['linear_comparison']==carry['linear_comparison']
    assert carry['column_ids']==old['column_ids']
    prior=carry['linear_comparison']
    assert prior['rank']==prior['augmented_rank']==BASE_RANK and len(old['rows'])==BASE_RANK
    def dense(v):
        y=decode(v)
        assert y.keys()<=set(ids)
        return [y.get(k,F(0)) for k in ids]
    x0=list(map(F,prior['particular']))
    Z=[dense(v) for v in prior['homogeneous_kernel_sparse']]
    assert len(Z)==INHERITED
    panel=[dense(r['nonzero_left'])+[F(r['target'])] for r in old['rows']]
    mt=A.LiveMeter()
    doc={k:v for k,v in old.items() if k not in
         {'measured_blocker','reusable_partial_work','metered_total','cost_by_stage','elapsed','peak_rss'}}
    doc.update(schema='p05-cumulative-85-117-133-constant-site32-contract-v1',
        native_receipt=NATIVE,native_audit=NATIVE_AUDIT,previous_partial=old['reusable_partial_work'],
        resume=dict(label=LABEL,index=CURSOR,first_unread=FIRST,width=WIDTH,nonzero_partial=119,
                    unread_in_read=1794,reused_complete_reads=sorted(DONE)),
        no_completed_physical_replay=True,no_signed_transpose_rebuild=True)
    def checkpoint():
        K.commit(a.out,doc|dict(metered_total=mt.work,cost_by_stage=dict(mt.buckets),
                    elapsed=monotonic()-start,peak_rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    checkpoint()
    try:
        mt.part='bind_only_count9_fixed_and_ordered_banks'
        ordered=E.hash_check('p05_full32_cartan_cumulative_85_117_final3-20261204.json',ORDERED)['ordered_count9_banks']
        assert ordered==old['actual_source_binding']['count9']
        cols={}
        transforms={}
        for r in (1,2):
            fm,om=ordered[str(r)]
            o,fix=load(om),load(fm)['columns']
            assert o['column_ids']==[[9,r,j] for j in range(17)] and o['fixed_bank_receipt']==fm['sha256']
            if r==1:
                assert o['normalization']=='G(w)' and len(fix)==WIDTH
            T=[list(map(F,v)) for v in o['columns']]
            assert len(T)==17 and all(len(v)==len(fix) for v in T)
            transforms[r]=T
            cols[r]=[{(r0,u,tuple(m)):F(x) for (r0,u,m),x in col} for col in fix]
            for j,b in enumerate(cols[r]):
                mt.stage=('index count9 bank',r,j)
                mt.inc(len(b))
                assert all(r0==r and r0+16-len(m)==9 for r0,u,m in b)
        f=M.Coefficients()
        cw,nodes,orb=W.orbit(f)
        hh=K.actual_h_functionals(f,cw,orb)
        readers={}
        def read(r,kind):
            tag=f'{(9,r)}:{kind}'
            entries=st['pullbacks'][tag]
            native=[((rr,u,tuple(m)),F(x)) for (rr,u,m),x in entries]
            assert all(rr==r for (rr,u,m),x in native)
            if tag in state['physical_progress']:
                rec=state['physical_progress'][tag]
                assert tag==LABEL and rec['entries']==entries and rec['cursor']==CURSOR
            else:
                rec=dict(entries=entries,cursor=0,partial=['0']*len(cols[r]))
                state['physical_progress'][tag]=rec
            acc=list(map(F,rec['partial']))
            rec['partial']=acc
            assert len(acc)==len(cols[r])
            p0=rec['cursor']
            for j,((rr,u,m),x) in enumerate(native[p0:],p0):
                mt.stage=('literal physical contraction',SITE,tag,j,(rr,u,m))
                if kind=='direct':
                    b=[v.get((rr,u,m),0) for v in cols[r]]
                else:
                    w=tuple(x-y for x,y in zip(cl.sum_weight(m),L.weights[u]))
                    h=hh.get((rr,w),{})
                    if not h:
                        b=[]
                    else:
                        if r not in readers:
                            readers[r]=A.CheckedReader(nodes,cols[r],mt)
                        b=readers[r].ev(h,u,m,rr)
                mt.inc(len(b))
                for i,y in enumerate(b):
                    if y:
                        acc[i]+=x*y
                rec['cursor']=j+1
            state['physical_progress'].pop(tag)
            state['physical'][tag]=list(map(str,acc))
            return acc
        mt.part='remaining_literal_count9_reads'
        def reuse(n):
            return [F(x)-F(y) for x,y in zip(state['physical'][f'{n}:direct'],state['physical'][f'{n}:section'])]
        x3=reuse(3)
        heads={('pole',j):-x3[j] for j in (0,1)}
        for n in (5,7):
            heads.update(zip(sorted(k for k in ids if k[0]==n),reuse(n),strict=True))
        for r in (1,2):
            d0=list(map(F,state['physical']['(9, 1):direct'])) if r==1 else read(r,'direct')
            h0=read(r,'section')
            assert len(d0)==len(h0)
            v=[x-y for x,y in zip(d0,h0)]
            heads.update({(9,r,j):dot(t,v) for j,t in enumerate(transforms[r])})
        assert set(heads)==set(ids) and not state['physical_progress']
        target=x3[2]
        row=[heads[k] for k in ids]+[target]
        new=[dot(z,row[:-1]) for z in Z]
        residual=target-dot(x0,row[:-1])
        doc['inherited_restriction']=dict(read=list(map(str,new)),target_minus_particular=str(residual),
                                          coefficient_rank=int(any(new)),augmented_rank=int(bool(any(new) or residual)))
        panel.append(row)
        fit=K.kernel_ids(panel,ids)
        k0,k1=rank([r[:-1] for r in panel]),rank(panel)
        assert (k0,k1)==(fit['rank'],fit['augmented_rank'])==(BASE_RANK+int(any(new)),BASE_RANK+int(bool(any(new) or residual)))
        if k0<k1:
            left={j:{i:v[j] for i,v in enumerate(panel) if v[j]} for j in range(125)}
            _,ker=cl.exact_kernel(left,len(panel))
            z=next(v for v in ker if dot(v,[r[-1] for r in panel]))
            assert all(not dot(z,[r[j] for r in panel]) for j in range(125))
            doc.update(gate_decided=True,separator=dict(weights=list(map(str,z)),
                target=str(dot(z,[r[-1] for r in panel])),all_125_columns_checked=True))
        else:
            x=list(map(F,fit['particular']))
            ker=[dense(v) for v in fit['homogeneous_kernel_sparse']]
            assert all(dot(x,t[:-1])==t[-1] for t in panel)
            assert len(ker)==rank(ker)==125-k0 and all(not dot(k,t[:-1]) for k in ker for t in panel)
        doc['rows']=old['rows']+[dict(chart_row_index=SITE,target_coordinate=st['site'],order=0,
            nonzero_left=[(k,str(x)) for k,x in heads.items() if x],target=str(target),
            component_vectors=state['physical'])]
        doc.update(site_complete=True,linear_comparison=fit,no_positive_order_test=True,full_membership=False)
    except (S.Bound,C.Stop) as ex:
        doc['measured_blocker']=list(ex.args)
        for rec in state['physical_progress'].values():
            rec['partial']=list(map(str,rec['partial']))
        doc['reusable_partial_work']=gzwrite(a.out.with_name(a.out.stem+'-partial.json.gz'),state)
    finally:
        checkpoint()


if __name__=='__main__':
    main()
