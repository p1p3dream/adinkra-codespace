#!/usr/bin/env python3
"""Lift the new 42000 Weyl directions and verify any natural prefix literally."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B,N,P,Q,J,Dual,WeylFrame,weyl,measure,fold,compress,graph,inputs,ERRORS)
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_d9_panel83_weyl_scalar_preflight import FROZEN,native
from p05_full32_metric_d9_panel84_weyl_carry import read_literals
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl

PARENT='db28ecb62524c4fd31903832f1dc25c8155b6a0e4b0fe979fcaf75aeeee16b7f'
H=(4,2,0,0,0)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    t0=monotonic()
    ip=d9('row84_weyl_functional')
    assert sha(ip)==PARENT
    a=A.load(ip)
    pp=a['stages'][-1]
    ids=list(map(tuple,pp['ids']))
    assert pp['type']=='42000' and pp['corrected_row84']==[47479,4899]
    x0=d9('panel84_87_grouped_resume')
    b=A.load(x0)
    q=A.load(x.carry)
    assert b['carry']==a['carry']==sha(x.carry)
    assert q['natural_unit84']==52470 and q['wave_substitution_exact_mod_prime']
    words,y=inputs()
    assert q['verified_product']==y[:84].tolist()
    row=list(range(84,88)); wr0=list(range(42,84)); wr=wr0+row
    tops=list(map(tuple,q['top_ids'])); piv=list(map(tuple,q['kernel_ids']))
    U=np.array(q['top_matrix'],dtype=np.int64)
    T0=np.array(q['tau'],dtype=np.int64)
    raw={tuple(k):v[:] for k,v in q['raw_cache']}
    for k,v in b['rows84_87_cache']:raw[tuple(k)].extend(v)
    R=np.array([raw[k] for k in tops],dtype=np.int64).T
    E0=np.array([raw[k] for k in piv],dtype=np.int64).T
    K0=(E0-R@T0)%P
    L=K0[42:]@Q.T.inverse(K0[:42])%P
    assert np.array_equal(L,b['prefix_eliminator'])
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    S=W@R@Q.T.inverse(U)%P
    assert np.array_equal(S@U%P,W@R%P)
    rho=np.array(b['projected_target'],dtype=np.int64)
    assert rho.tolist()==[38958,26910,20416,17995]
    out=dict(schema='p05-d9-weyl42000-extended-natural-prefix-v1',parent=PARENT,
        carry=sha(x.carry),old_natural_unit=52470,prime=P,cap=Q.CAP,ids=ids,axes={},
        cached_row84=pp['corrected_row84'],tested_target=rho.tolist(),row_order=row,
        no_old_cross_source_or_42000_full_route_replay=True)
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()
    stage='reuse normalized genuine 42000 pair'
    try:
        f=WeylFrame()
        p=A.load(FROZEN.with_suffix('.json'))
        r=native(f,p);nu=p['norms']
        wl=[words[i] for i in wr]
        rd=Dual(wl,np.eye(len(wl),dtype=np.int64),lambda v:None,check_left=False).reader
        tf,lo,_,n=rd.high('symmetric_traceless','42000')
        assert tf.F.up==f.F.up and n['E']==p['left']['reused']
        e=lo[0]
        chart=A.load(DOC/'p05_full32_metric_top_chart-20261203.json')['chart_rows']
        tw=LiteralWeyl(f)
        raw_lower=N.E.packets(f,wl)
        values=[pp['corrected_row84']]
        for i in range(1,4):
            stage=('distinct projected row',84+i)
            pk1,_=tw.packets(chart,np.flatnonzero(S[i]))
            pp1=fold(raw_lower,W[i],0)+fold(pk1,(-S[i])%P,0)
            z,src=compress(pp1,H,emit=True,nrows=1,work_cap=Q.CAP)
            pk=[(0,w,w,dict(q),dict(e0[0]),()) for w,q,e0 in src]
            pl=Q.FactoredPlan(f,H,{t[2] for t in pk})
            g=graph(pl,pk)
            w={}
            out['axes'][str(84+i)]=w
            measure(f,pp1,[1],H,e,r,nu,ids,w,save,x.out.with_name(x.out.stem+f'-row{84+i}-dots.json'),
                    prepared=(z,pk,pl,g))
            if 'values' not in w:return
            values.append(w['values'])
        V=np.array(values,dtype=np.int64)
        rank=Q.B.minor(V);aug=Q.B.minor(np.column_stack((V,rho)))
        out.update(projected_matrix=V.tolist(),rank=rank['rank'],augmented_rank=aug['rank'],
                   projected_pivot_rows=[84+i for i in rank['rows']],projected_pivot_ids=[ids[i] for i in rank['cols']])
        if aug['rank']>rank['rank']:
            I=rank['rows'];J0=rank['cols']
            for j in range(4):
                if j in I:continue
                e0=np.eye(4,dtype=np.int64)[j]
                e0[I]=(-V[j,J0]@Q.T.inverse(V[np.ix_(I,J0)]))%P
                if e0@rho%P:
                    assert not (e0@V%P).any()
                    out['separator']=dict(weights=e0.tolist(),target=int(e0@rho%P),rows=row)
                    break
        save()
        # Evaluate unmeasured individual coordinates for the new columns,
        # not the prior selected top, basis columns, or measured folds.
        stage='new raw 42000 full upper vectors'
        fs={}
        out['new_literal_upper']=fs
        pk,_=tw.packets(chart,range(42))
        t=np.array(read_literals(f,H,e,r,nu,pk,list(range(42)),fs,save),dtype=np.int64).T
        tau=Q.T.inverse(U)@t%P
        assert np.array_equal(U@tau%P,t)
        stage='new raw 42000 lower prefix'
        fs={}
        out['new_literal_lower_prefix']=fs
        pk=[z for z in raw_lower if z[0]<42]
        z=np.array(read_literals(f,H,e,r,nu,pk,wr0,fs,save),dtype=np.int64).T
        z1=(V+L@z+S@t)%P
        D=np.vstack((z,z1))
        J1=(D-R@tau)%P
        assert np.array_equal(W@J1%P,V)
        out.update(new_raw_upper=t.tolist(),new_raw_lower=D.tolist(),new_top_coefficients=tau.tolist(),
                   reconstructed_raw_lower_rows84_87=z1.tolist())
        u=Q.B.minor(V[:1])
        assert u['rank']==1
        ns=Q.B.minor(V[:2])
        d=ns['rank']
        cc=list(range(2)) if d==2 else [0]
        assert V[0,0]==47479
        def verify(rr,JJ):
            ir=list(rr)
            ix=[42+i for i in rr]
            I=list(range(42))+ix
            M=np.block([[U,U@T0%P,t[:,JJ]],[R[I],E0[I],D[np.ix_(I,JJ)]]])
            eq=np.r_[y[:84],y[84+np.array(ir)]]
            k=Q.T.inverse(M)@eq%P
            assert np.array_equal(M@k%P,eq)
            unit=J.determinant(M,P)
            assert unit==52470*J.determinant(V[np.ix_(ir,JJ)],P)%P
            return unit,k.tolist(),eq.tolist()
        u,c,target=verify([0],[0])
        assert u==49189 and c[-1]==1741
        out['natural85']=dict(unit=u,columns=tops+piv+[ids[0]],same_literal_target=target,
                              verified_substitution=True,coefficients=c)
        if d==2:
            u,c,target=verify([0,1],cc)
            out['natural86']=dict(unit=u,columns=tops+piv+[ids[j] for j in cc],same_literal_target=target,
                                  verified_substitution=True,coefficients=c)
        if aug['rank']==rank['rank']:
            I=rank['rows'];J0=rank['cols']
            u,c,_=verify(I,J0)
            T0D=np.column_stack((T0,tau[:,J0]))
            X=np.block([[U,U@T0D%P],[R,E0,D[:,J0]]])
            y88=X@np.array(c)%P
            assert np.array_equal(y88,y[:88])
            out['modular_88_fit']=dict(coefficients=c,verified_product=y88.tolist(),exact_claim=False)
        out['literal_extended_prefix_verified']=True
    except ERRORS as ex:
        out['blocker']=dict(stage=stage,detail=repr(ex))
    save()


if __name__=='__main__':
    main()
