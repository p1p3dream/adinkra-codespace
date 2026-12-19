#!/usr/bin/env python3
"""Projected normalized direct Weyl siblings on the folded 88..91 panel."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,N,P,Q,J,Dual,WeylFrame,measure,fold,compress,graph,inputs,ERRORS)
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_d9_panel88_weyl_materialize import rebind,FOLD
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl

CROSS='e153420fdbdab936a98095bbdd8f337bed3f67f9b897bed2f8d8e4881da8ad1a'


def context(carry):
    f=d9('panel88_91_bootstrap')
    assert sha(f)==CROSS
    b=A.load(f)
    a=A.load(carry)
    assert b['carry']==sha(carry) and b['all_88_old_crosses_verified']
    assert a['natural_unit88']==43374 and a['literal_full_substitution']
    words,y=inputs()
    assert a['verified_product']==y[:88].tolist()
    rows=b['rows']
    assert rows==[88,89,90,91]
    wr=list(range(42,92))
    tops=list(map(tuple,a['top_ids']))
    piv=list(map(tuple,a['kernel_ids']))
    R0={tuple(k):v[:] for k,v in a['raw_cache']}
    for k,v in b['new_cache']:
        assert len(R0[tuple(k)])==46
        R0[tuple(k)].extend(v)
    R=np.array([R0[k] for k in tops],dtype=np.int64).T
    E=np.array([R0[k] for k in piv],dtype=np.int64).T
    U=np.array(a['top_matrix'],dtype=np.int64)
    tau=np.array(a['tau'],dtype=np.int64)
    K=(E-R@tau)%P
    assert np.array_equal(K[:46],a['corrected_kernel'])
    assert J.determinant(K[:46],P)*8949%P==43374
    L=K[46:]@Q.T.inverse(K[:46])%P
    assert np.array_equal(L,b['prefix_eliminator'])
    W=np.column_stack((-L,np.eye(4,dtype=np.int64)))%P
    assert not (W@K%P).any()
    C=W@R@Q.T.inverse(U)%P
    assert np.array_equal(C@U%P,W@R%P)
    r=(y[88:92]-R[46:]@np.array(a['btop'])-E[46:]@np.array(a['kernel_coefficients']))%P
    assert r.tolist()==b['projected_residual']==[40699,1766,19183,15964]
    return words,y,rows,wr,tops,piv,R0,R,E,U,tau,L,W,C,r


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    t0=monotonic()
    words,y,rows,wr,tops,piv,raw,R,E,U,T,L,W,C,rho=context(x.carry)
    f0=d9('panel86_87_weyl_next')
    assert sha(f0)==FOLD
    b=A.load(f0)
    d=A.load(x.carry)
    z={k:U@np.array(d['tau'])[:,i]%P for i,k in enumerate(piv)}
    out=dict(schema='p05-d9-panel88-91-projected-native-weyl-siblings-v1',cross=CROSS,carry=sha(x.carry),
        binding_receipt=FOLD,prime=P,cap=Q.CAP,rows=rows,target=rho.tolist(),old_unit88=43374,
        roster=[],groups=[],tested=[],gains=[],unchanged_selected_cells=352,no_old_source_top_or_cross_replay=True)
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        q=x.out.with_suffix('.tmp')
        q.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');q.replace(x.out)
    def reg(k,v,G):
        a=np.asarray(v,dtype=np.int64)
        r=dict(id=k,vector=a.tolist())
        out['tested'].append(r)
        A0=np.array([q[1] for q in G]+[a],dtype=np.int64).T
        rk=Q.B.minor(A0)['rank']
        if rk>len(G):
            G.append((k,a))
            aug=Q.B.minor(np.column_stack((A0,rho)))['rank']
            out['gains'].append(dict(id=k,vector=a.tolist(),projected_rank=rk,target_augmented_rank=aug,
                                     target_in_modular_span=aug==rk))
        save()
    save()
    stage='bind normalized sibling roster'
    gain=[]
    try:
        f=WeylFrame()
        wl=[words[j] for j in wr]
        rd=Dual(wl,W,lambda _:None,check_left=False).reader
        chart=A.load(DOC/'p05_full32_metric_top_chart-20261203.json')['chart_rows']
        ctl=LiteralWeyl(f)
        all_top,_=ctl.packets(chart,range(42))
        lp=N.E.packets(f,wl)
        bs=[fold(lp,W[i],0)+fold(all_top,(-C[i])%P,0) for i in range(4)]
        projected=[]
        for lab in ('43000','42110'):
            stage=('actual selected/unselected roster',lab)
            h,lo,vr,nu=rebind(f,rd,b,lab)
            ids=[('weyl',lab,0,j) for j in range(len(vr))]
            assert len(lo)==1
            sel=[k for k in ids if k in piv]
            un=[k for k in ids if k not in piv]
            assert len(sel)==1 and len(un)>0
            control=sel[0]
            a0=W@np.array(raw[control])%P
            a1=C@z[control]%P
            assert np.array_equal(a0,a1) and np.any(a0)
            out['roster'].append(dict(highest=lab,all_ids=ids,selected=sel,new=un,norms=nu,
                    cached_control=dict(id=control,old_lower_folds=a0.tolist(),old_top_contribution=a1.tolist())))
            combo=un+sel
            g0=dict(highest=lab,ids=combo,axes=[],selected_control=control)
            out['groups'].append(g0)
            save()
            vv=[]
            for i,p0 in enumerate(bs):
                stage=('shared projected adjoint',lab,88+i)
                st,src=compress(p0,h,emit=True,nrows=1,work_cap=Q.CAP)
                pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
                pl=Q.FactoredPlan(f,h,{r[2] for r in pk})
                g=graph(pl,pk)
                v=dict(row=88+i)
                g0['axes'].append(v)
                measure(f,p0,[1],h,lo[0],[vr[k[3]] for k in combo],[nu[k[3]] for k in combo],
                        combo,v,save,x.out.with_name(x.out.stem+f'-{lab}-row{88+i}-dots.json'),
                        prepared=(st,pk,pl,g))
                if 'values' not in v:raise RuntimeError((lab,88+i,v.get('blocker')))
                assert v['values'][-1]==0
                vv.append(v['values'][:-1])
            g0['selected_control_verified_all_rows']=True
            v1=np.array(vv)
            for k,v2 in zip(un,v1.T,strict=True):reg(k,v2,gain)
            if len(gain)==4:break
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    M=np.asarray([g[1] for g in gain],dtype=np.int64).reshape(-1,4).T
    rr=Q.B.minor(M)
    aa=Q.B.minor(np.column_stack((M,rho)))
    out.update(projected_rank=rr['rank'],augmented_rank=aa['rank'],projected_matrix=M.tolist(),
               pivot_rows=[88+i for i in rr['rows']],pivot_ids=[gain[i][0] for i in rr['cols']])
    if rr['rank']<aa['rank']:
        I=rr['rows'];jj=rr['cols']
        for i in range(4):
            if i in I:continue
            ell=np.eye(4,dtype=np.int64)[i]
            if I:ell[I]=(-M[i,jj]@Q.T.inverse(M[np.ix_(I,jj)]))%P
            if ell@rho%P:
                assert not (ell@M%P).any()
                out['separator']=dict(weights=ell.tolist(),target=int(ell@rho%P))
                break
    save()


if __name__=='__main__':
    main()
