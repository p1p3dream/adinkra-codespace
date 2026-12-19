#!/usr/bin/env python3
"""Literal prefix check for the independent projected 88..91 Weyl siblings."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import DOC,A,N,P,Q,J,Dual,WeylFrame,measure,fold,compress,graph,ERRORS
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_d9_panel88_91_weyl_siblings import context,CROSS
from p05_full32_metric_d9_panel92_95_weyl_roster import context as context92,CROSS as CROSS92,CROSS96
from p05_full32_metric_d9_panel88_weyl_materialize import rebind,FOLD
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--start',type=int,choices=(88,92,96),default=88)
    ap.add_argument('--projected',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    t0=monotonic()
    start=x.start
    stop=start+4
    prefix=start-42
    base=x.projected or d9('panel88_91_weyl_siblings' if start==88 else f'panel{start}_{stop-1}_weyl_roster')
    cross={88:CROSS,92:CROSS92,96:CROSS96}[start]
    a=A.load(base)
    assert a['carry']==sha(x.carry) and a['cross']==cross
    assert not a.get('blocker') or a['projected_rank']>0
    b=d9('panel86_87_weyl_next')
    assert a.get('binding_receipt',FOLD)==FOLD==sha(b)
    binds=A.load(b)
    words,y,rows,wr,tops,piv,raw,R,E,U,T,L,W,C,rho=(context(x.carry) if start==88 else context92(x.carry,start))
    V=np.array(a['projected_matrix'],dtype=np.int64)
    ids=list(map(tuple,a['pivot_ids']))
    rk=Q.B.minor(V);ar=Q.B.minor(np.column_stack((V,rho)))
    assert rk['rank']==a['projected_rank']==len(ids)>0 and ar['rank']==a['augmented_rank']
    out=dict(schema='p05-d9-weyl-siblings-literal-prefix-lift-v1',parent=sha(base),carry=sha(x.carry),
        cross=cross,prime=P,cap=Q.CAP,rows=rows,projected_matrix=V.tolist(),independent_ids=ids,
        projected_rank=rk['rank'],augmented_rank=ar['rank'],old_cells_unchanged=4*start,old_unit=a.get("old_unit88",a.get("old_unit",a.get("old_unit92"))),
        new_literal_groups=[],checked_natural_prefixes=[],no_projected_fold_or_old_source_replay=True)
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=x.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n');tmp.replace(x.out)
    save()
    stage='literal raw initial'
    try:
        f=WeylFrame()
        rr=list(range(42,start))
        wl=[words[j] for j in rr]
        rd=Dual(wl,np.eye(len(wl),dtype=np.int64),lambda _:None,check_left=False).reader
        chart=A.load(DOC/'p05_full32_metric_top_chart-20261203.json')['chart_rows']
        pt,_=LiteralWeyl(f).packets(chart,range(42))
        pr=N.E.packets(f,wl)
        bt=defaultdict(list);br=defaultdict(list);by=defaultdict(list)
        for i,*k in pt:bt[i].append((0,*k))
        for i,*k in pr:br[i].append((0,*k))
        for k in ids:by[k[1]].append(k)
        upper={};lower={}
        for name,ks in by.items():
            stage=('native basis',name)
            if any(k['highest']==name for k in binds['new_bindings']):
                h,e,r,nu=rebind(f,rd,binds,name)
            else:
                origin=a.get('binding_origins',{}).get(name)
                stem=base.with_name(origin) if origin else base
                h,e,r,nu=rebind(f,rd,a,name,binding_stem=stem)
            g=dict(ids=ks,native_norms=[nu[k[3]] for k in ks],upper=[],lower=[])
            out['new_literal_groups'].append(g)
            cache={}
            for tag,packet,natural,target in [('upper',bt,list(range(42)),upper),('lower',br,rr,lower)]:
                V0=[]
                for j,i in enumerate(natural):
                    stage=('new literal disjoint adjoint',name,tag,i)
                    r0=dict(row=i)
                    g[tag].append(r0)
                    p0=packet[j]
                    stat,src=compress(fold(p0,[1],0),h,emit=True,nrows=1,work_cap=Q.CAP)
                    sig=stat['compressed_packet_digest']
                    if sig in cache:
                        old,x0=cache[sig]
                        r0.update(value=x0,reused_literal_formula=old,packet_sha256=sig)
                    elif not src:
                        x0=[0]*len(ks)
                        r0.update(value=x0,empty_weight_support=True,packet_sha256=sig,
                                  charged=sum(stat['arithmetic_work']))
                    else:
                        pk=[(0,w,w,dict(q),dict(e0[0]),()) for w,q,e0 in src]
                        pl=Q.FactoredPlan(f,h,{c[2] for c in pk})
                        rg=graph(pl,pk)
                        measure(f,p0,[1],h,e[0],[r[k[3]] for k in ks],[nu[k[3]] for k in ks],ks,r0,save,
                                x.out.with_name(x.out.stem+f'-{name}-{tag}{i}-dots.json'),prepared=(stat,pk,pl,rg))
                        if 'values' not in r0:return
                        x0=r0['values']
                        r0['value']=x0
                        cache[sig]=(f'{tag}{i}',x0)
                    V0.append(x0)
                    save()
                for k,a0 in zip(ks,np.asarray(V0).T,strict=True):target[k]=a0
        Ta=np.array([upper[k] for k in ids],dtype=np.int64).T
        D0=np.array([lower[k] for k in ids],dtype=np.int64).T
        Dt=(V+L@D0+C@Ta)%P
        D=np.vstack((D0,Dt))
        t1=Q.T.inverse(U)@Ta%P
        assert np.array_equal(W@(D-R@t1)%P,V)
        out.update(new_raw_top=Ta.tolist(),new_raw_lower=D.tolist(),new_top_coefficients=t1.tolist())
        stage='literal target substitutions'
        def check(ir,jr):
            n=len(jr)
            old=list(range(prefix))+[prefix+i for i in ir]
            tar=np.r_[y[:start],y[[start+i for i in ir]]]
            X=np.block([[U,U@T%P,Ta[:,jr]],[R[old],E[old],D[np.ix_(old,jr)]]])
            t=Q.T.inverse(X)@tar%P
            d=J.determinant(X,P)
            assert d==out["old_unit"]*J.determinant(V[np.ix_(ir,jr)],P)%P
            assert np.array_equal(X@t%P,tar)
            return t,d,tar
        for n in range(1,5):
            m=Q.B.minor(V[:n])
            if m['rank']<n:break
            j=sorted(m['cols'])
            t,u,target=check(list(range(n)),j)
            out['checked_natural_prefixes'].append(dict(length=start+n,unit=u,coefficients=t.tolist(),
                  new_ids=[ids[k] for k in j],literal_product=target.tolist()))
        if rk['rank']==ar['rank']:
            j=rk['cols']
            t,u,_=check(rk['rows'],j)
            X=np.block([[U,U@T%P,Ta[:,j]],[R,E,D[:,j]]])
            prod=X@t%P
            assert np.array_equal(prod,y[:stop])
            out[f'verified_all_{stop}_common_product']=prod.tolist()
            if rk['rank']==4:
                t=out['checked_natural_prefixes'][-1]['coefficients']
                T1=np.column_stack((T,t1))
                K1=(np.column_stack((E,D))-R@T1)%P
                for j,k in enumerate(ids):raw[k]=D[:,j].tolist()
                out[f'literal_natural{stop}_carry']=dict(unit=u,top_matrix=U.tolist(),tau=T1.tolist(),
                    top_ids=tops,kernel_ids=piv+ids,raw_cache=list(raw.items()),corrected_kernel=K1.tolist(),
                    btop=t[:42],kernel_coefficients=t[42:],verified_product=y[:stop].tolist())
        elif out['checked_natural_prefixes']:
            v=out['checked_natural_prefixes'][-1]
            inds=[ids.index(tuple(k)) for k in v['new_ids']]
            X=np.block([[U,U@T%P,Ta[:,inds]],[R,E,D[:,inds]]])
            r=(y[:stop]-X@v['coefficients'])%P
            assert not r[:v['length']].any()
            out['remaining_target']=dict(rows=list(range(v['length'],stop)),values=r[v['length']:].tolist())
    except ERRORS as ex:
        out['blocker']=dict(stage=stage,detail=repr(ex))
    save()


if __name__=='__main__':
    main()
