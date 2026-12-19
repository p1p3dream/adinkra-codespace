#!/usr/bin/env python3
"""Materialize the two Weyl pivots using disjoint literal adjoint rows."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from tarfile import open as taropen
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,N,P,Q,J,B8,Dual,WeylFrame,weyl,projection_form,measure,fold,compress,graph,inputs,ERRORS)
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl

FOLD='80f92a1f112d4d4bc065948cb3bff1bb7240df999f51ad46ffd65823b89ddcf3'


def rebind(f,rd,parent,lab,*,binding_stem=None):
    d=next(x for x in parent['new_bindings'] if x['highest']==lab)
    b=(d9('panel86_87_weyl_next',f'-{lab}-binding.tgz') if binding_stem is None else
       binding_stem.with_name(binding_stem.stem+f'-{lab}-binding.tgz'))
    assert sha(b)==d['binding_sha256']
    h=tuple(map(int,lab));w=B8.ew(tuple(2*x for x in h))
    with taropen(b) as t:
        def get(side,keys,proof):
            a,b=(t.extractfile(f'{lab}/{side}-highest.{s}').read() for s in ('in','out'))
            assert sha256(a).hexdigest()==proof['input_sha256'] and sha256(b).hexdigest()==proof['output_sha256']
            head,_,*rs=b.splitlines()
            assert int(head.split()[0])==len(keys)==proof['weight_size']
            assert int(head.split()[-1])==proof['minor'] and len(rs)==proof['highest_multiplicity']
            return [{k:a for k,a in zip(keys,row,strict=True) if a} for row in
                    (map(int,rr.split()[1:]) for rr in rs)]
        r=get('R',f.basis(w),d['right_highest'])
        if 'left' in d:
            assert h[0]==4
            kk=[sum(1<<i for i in z) for z in combinations(B8.ACT,8)
                if sum(Q.WW[i] for i in z)==w]
            e=get('E',kk,d['left'])
        else:
            ff,e,_,m=rd.high('symmetric_traceless',lab)
            assert ff.F.up==f.F.up and m['E']==d['left_archived']
    r,nm=B8.orthogonal_highs(f,r)
    assert nm==d['normalization']
    nu=[projection_form(f,v,weyl(f,v)) for v in r]
    assert nu==nm['unit_pivots']
    return h,e,r,nu


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    t0=monotonic()
    z=d9('panel86_87_weyl_next')
    assert sha(z)==FOLD
    b=A.load(z)
    assert b['projected_rank']==b['augmented_rank']==2
    assert b['blocker']['stage']==['new literal lift',['weyl','43000',0,1]]
    V=np.array(b['projected_matrix'],dtype=np.int64)
    assert V.tolist()==[[37956,33042],[13704,30944]]
    ds=list(map(tuple,b['pivot_ids']))
    ref=d9('panel84_87_weyl_lift')
    a=A.load(ref);q=A.load(x.carry)
    assert b['carry']==sha(ref) and a['carry']==sha(x.carry)
    co=A.load(d9('panel84_87_grouped_resume'))
    words,y=inputs()
    ids=list(map(tuple,a['ids']))
    tops=list(map(tuple,q['top_ids']));piv=list(map(tuple,q['kernel_ids']))+ids
    U=np.array(q['top_matrix'],dtype=np.int64)
    Ti=np.column_stack((q['tau'],a['new_top_coefficients']))
    raw={tuple(k):v[:] for k,v in q['raw_cache']}
    for k,ee in co['rows84_87_cache']:raw[tuple(k)].extend(ee)
    for i,k in enumerate(ids):raw[k]=[d[i] for d in a['new_raw_lower']]
    R=np.array([raw[k] for k in tops],dtype=np.int64).T
    E=np.array([raw[k] for k in piv],dtype=np.int64).T
    K=(E-R@Ti)%P
    x0=np.array(a['natural86']['coefficients'])
    M=np.block([[U,U@Ti%P],[R,E]])
    assert J.determinant(M[:86],P)==55898 and np.array_equal(M[:86]@x0%P,y[:86])
    rho=(y[86:88]-M[86:]@x0)%P
    assert rho.tolist()==[60528,15896]
    L=K[44:]@Q.T.inverse(K[:44])%P
    W=np.column_stack((-L,np.eye(2,dtype=np.int64)))%P
    assert not (W@K%P).any()
    C=W@R@Q.T.inverse(U)%P
    out=dict(schema='p05-d9-disjoint-weyl-materialized88-v1',parent=FOLD,previous_literal86=sha(ref),prime=P,
        cap=Q.CAP,old_unit=55898,archived_two_residual_ids=ds,archived_two_residual_matrix=V.tolist(),
        no_capped_forward_or_fold_replay=True,read_groups=[],literal_full_substitution=False)
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        p=x.out.with_suffix('.tmp')
        p.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');p.replace(x.out)
    save()
    stage='bind archive'
    try:
        f=WeylFrame()
        rows=list(range(42,86))
        wl=[words[i] for i in rows]
        rd=Dual(wl,np.eye(len(wl),dtype=np.int64),lambda _:None,check_left=False).reader
        labels=A.load(DOC/'p05_full32_metric_top_chart-20261203.json')['chart_rows']
        top_pk,_=LiteralWeyl(f).packets(labels,range(42))
        low_pk=N.E.packets(f,wl)
        tp=defaultdict(list);lp=defaultdict(list)
        for i,*q0 in top_pk:tp[i].append((0,*q0))
        for i,*q0 in low_pk:lp[i].append((0,*q0))
        Tj=[];Rj=[]
        for j,k in enumerate(ds):
            lab=k[1]
            h,e,r,norms=rebind(f,rd,b,lab)
            g=dict(id=k,upper=[],lower=[],native_norm=norms[k[3]])
            out['read_groups'].append(g)
            t1=[];r1=[]
            quotient={}
            for name,ix,pack,supply in (('upper',list(range(42)),tp,t1),('lower',rows,lp,r1)):
                for a0,i in enumerate(ix):
                    stage=('fresh literal only',k,name,i)
                    p0=pack[a0]
                    r0=dict(row=i)
                    g[name].append(r0)
                    stat,src=compress(fold(p0,[1],0),h,emit=True,nrows=1,work_cap=Q.CAP)
                    sig=stat['compressed_packet_digest']
                    if sig in quotient:
                        ref,v0=quotient[sig]
                        r0.update(algebraic_reuse=ref,packet_sha256=sig,value=v0)
                    elif not src:
                        v0=0
                        r0.update(empty_compressed_support=True,packet_sha256=sig,value=0,
                                  charged=sum(stat['arithmetic_work']))
                    else:
                        pk=[(0,w,w,dict(q0),dict(e0[0]),()) for w,q0,e0 in src]
                        pl=Q.FactoredPlan(f,h,{g0[2] for g0 in pk})
                        z=graph(pl,pk)
                        measure(f,p0,[1],h,e[0],[r[k[3]]],[norms[k[3]]],[k],r0,save,
                                x.out.with_name(x.out.stem+f'-{lab}-{name}{i}-dots.json'),
                                prepared=(stat,pk,pl,z))
                        if 'values' not in r0:return
                        v0=r0['values'][0]
                        quotient[sig]=(f'{name}{i}',v0)
                        r0['value']=v0
                    supply.append(v0)
                save()
            assert len(t1)==42 and len(r1)==44
            tail=(V[:,j]+L@r1+C@t1)%P
            Tj.append(t1);Rj.append([*r1,*tail.tolist()])
            assert np.array_equal(W@Rj[-1]%P,(V[:,j]+C@t1)%P)
            Ta=np.array(Tj,dtype=np.int64).T
            D=np.array(Rj,dtype=np.int64).T
            ns=len(Tj)
            X=np.block([[U,U@Ti%P,Ta],[R[:44+ns],E[:44+ns],D[:44+ns]]])
            yy=y[:86+ns]
            u=J.determinant(X,P)
            assert u==55898*J.determinant(V[:ns,:ns],P)%P
            zz=Q.T.inverse(X)@yy%P
            assert np.array_equal(X@zz%P,yy)
            out[f'natural{86+ns}']=dict(unit=u,product=yy.tolist(),coefficients=zz.tolist(),genuine_ids=tops+piv+ds[:ns])
            save()
        T1=np.column_stack((Ti,Q.T.inverse(U)@Ta%P))
        E1=np.column_stack((E,D))
        K1=(E1-R@T1)%P
        assert J.determinant(K1,P)*8949%P==out['natural88']['unit']
        t=out['natural88']['coefficients']
        for j,k in enumerate(ds):raw[k]=D[:,j].tolist()
        out.update(literal_full_substitution=True,natural_unit88=out['natural88']['unit'],
                   top_ids=tops,kernel_ids=piv+ds,tau=T1.tolist(),corrected_kernel=K1.tolist(),
                   top_matrix=U.tolist(),btop=t[:42],kernel_coefficients=t[42:],
                   raw_cache=list(raw.items()),verified_product=y[:88].tolist())
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


if __name__=='__main__':
    main()
