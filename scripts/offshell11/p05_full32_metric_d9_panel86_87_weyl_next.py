#!/usr/bin/env python3
"""Two residual Weyl functionals, verified against the literal natural 86-row carry."""
from argparse import ArgumentParser
from pathlib import Path
from shutil import copy2
from tempfile import mkdtemp
from tarfile import open as taropen
from time import monotonic
from subprocess import CalledProcessError
import json
import resource
import numpy as np

from p05_full32_metric_d9_panel81_weyl_crosses import (
    DOC,A,B,N,P,Q,J,B8,Dual,WeylFrame,weyl,restore,H,measure,fold,compress,graph,inputs,ERRORS,
    projection_form,INVENTORY)
from p05_full32_metric_d9_panel83_grouped_cache import d9,sha
from p05_full32_metric_b8_traceless_weyl import LiteralWeyl
from p05_full32_metric_d9_panel84_weyl_carry import read_literals
from p05_full32_metric_d9_compact_eval_basis import solver

PARENT='3885fe521f9557d0901326ecdda01248579cba81e5e2490c1ae9427f8267bbb5'
D0=('weyl','41000',0,0)
D1=('weyl','41000',0,1)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    t0=monotonic()
    p=d9('panel84_87_weyl_lift_audit')
    assert sha(p)==PARENT
    a=A.load(p)
    b=d9('panel84_87_weyl_lift')
    assert a['lift_receipt']==sha(b)
    w=A.load(b)
    q=A.load(x.carry)
    assert a['carry']==w['carry']==sha(x.carry)
    co=d9('panel84_87_grouped_resume')
    v=A.load(co)
    words,y=inputs()
    tops=list(map(tuple,q['top_ids']))
    piv=list(map(tuple,q['kernel_ids']))+list(map(tuple,w['ids']))
    U=np.array(q['top_matrix'],dtype=np.int64)
    T=np.column_stack((q['tau'],w['new_top_coefficients']))
    raw={tuple(k):v[:] for k,v in q['raw_cache']}
    for k,ee in v['rows84_87_cache']:raw[tuple(k)].extend(ee)
    for j,k in enumerate(w['ids']):raw[tuple(k)]=[r[j] for r in w['new_raw_lower']]
    R=np.array([raw[k] for k in tops],dtype=np.int64).T
    E=np.array([raw[k] for k in piv],dtype=np.int64).T
    K=(E-R@T)%P
    X=np.block([[U,U@T%P],[R,E]])
    x0=np.array(w['natural86']['coefficients'])
    assert np.array_equal(X[:86]@x0%P,y[:86]) and J.determinant(X[:86],P)==55898
    rho=(y[86:88]-X[86:]@x0)%P
    assert rho.tolist()==[60528,15896]
    L=np.array([[1534,63253,1,0],[54290,11392,0,1]],dtype=np.int64)
    old=np.array(w['projected_matrix'])
    assert not (L@old%P).any()
    W=L@np.column_stack((-np.array(v['prefix_eliminator']),np.eye(4,dtype=np.int64)))%P
    assert not (W@K%P).any() and np.array_equal(W[:,44:],np.eye(2,dtype=np.int64))
    C=W@R@Q.T.inverse(U)%P
    direct=A.load(d9('panel83_weyl41000_direct'))
    V=np.array(direct['top_weights'])
    ii=sorted(Q.B.minor(V)['cols'])
    assert len(ii)==2
    dc=C[:,ii]@Q.T.inverse(V[:,ii])%P
    cc=(C-dc@V)%P
    cached=np.column_stack((direct['alpha'],direct['beta']))
    c1=dc@cached[1]%P
    eval1=W@np.array(raw[D1])%P-cc@(U@np.array(q['top_tau_new_direct'])%P)%P
    assert np.array_equal(eval1%P,c1)
    out=dict(schema='p05-d9-weyl-two-residuals-natural86-v1',parent=PARENT,carry=a['lift_receipt'],
        prime=P,cap=Q.CAP,old_natural_unit=55898,rows=[86,87],target=rho.tolist(),old_L=L.tolist(),
        old_selected_crosses_unchanged=True,no_old_fold_or_source_replay=True,
        cached_copy1_expected_control=c1.tolist(),tested=[],gains=[],stages=[],preflight=[])
    def save():
        out.update(seconds=monotonic()-t0,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        q0=x.out.with_suffix('.tmp')
        q0.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');q0.replace(x.out)
    save()
    stage='archived direct 41000'
    try:
        f=WeylFrame()
        wr=list(range(42,88))
        wl=[words[j] for j in wr]
        rd=Dual(wl,np.eye(len(wl),dtype=np.int64),lambda _:None,check_left=False).reader
        cp=DOC/'p05_full32_metric_top_chart-20261203.json'
        chart=A.load(cp)['chart_rows']
        tw=LiteralWeyl(f)
        raw_lower=N.E.packets(f,wl)
        a86=[fold(raw_lower,w,0) for w in W]
        top_f={}
        norm_cache={}
        gain=[]
        def top_packets(co):
            sig=tuple(map(int,co))
            if sig not in top_f:
                uu,_=tw.packets(chart,np.flatnonzero(co))
                top_f[sig]=fold(uu,(-co)%P,0)
            return top_f[sig]
        def arm(h,e,rs,norms,ids,c,bias,label):
            t=dict(ids=ids,right_norms=norms,highest=h,axes=[],combined_top_correction=c.tolist(),
                   bound_top_offsets=bias.tolist())
            out['stages'].append(t)
            mm=[]
            for i in range(2):
                pq=a86[i]+top_packets(c[i])
                stat,src=compress(pq,h,emit=True,nrows=1,work_cap=Q.CAP)
                pk=[(0,w,w,dict(q),dict(e[0]),()) for w,q,e in src]
                pl=Q.FactoredPlan(f,h,{x[2] for x in pk})
                g=graph(pl,pk)
                z={}
                t['axes'].append(z)
                measure(f,pq,[1],h,e,rs,norms,ids,z,save,
                        x.out.with_name(x.out.stem+f'-{label}-row{86+i}-dots.json'),
                        prepared=(stat,pk,pl,g))
                if 'values' not in z:return None
                mm.append(z['values'])
            raw=np.array(mm,dtype=np.int64)
            t.update(raw_adjoint=raw.tolist(),corrected=(raw-bias).tolist())
            save()
            return (raw-bias)%P
        def test(k,h,e,r,nm,vec):
            z=dict(id=k,projected=vec.tolist())
            out['tested'].append(z)
            A0=np.array([v[1] for v in gain]+[vec],dtype=np.int64).T
            rk=Q.B.minor(A0)['rank']
            aug=Q.B.minor(np.column_stack((A0,rho)))['rank']
            if rk>len(gain):
                gain.append((k,vec))
                norm_cache[k]=(h,e,r,nm)
                out['gains'].append(dict(id=k,vector=vec.tolist(),rank=rk,
                                         augmented_rank=aug,modular_target_in_span=rk==aug))
            save()
        r,nu,arch=restore(f)
        f1,lo,_,lf=rd.high('symmetric_traceless','41000')
        assert f1.F.up==f.F.up and lf['E']==arch['reused_left_highest']
        z=arm(H,lo[0],r,nu,[D0,D1],cc,dc@cached.T%P,'41000')
        if z is None:return
        assert not z[:,1].any()
        out['control_cached_copy1_matched']=True
        test(D0,H,lo[0],r[0],nu[0],z[:,0])
        stage='cost genuine unread direct families on both folded weights'
        # Restrict to the already inexpensive highest-size band; no
        # generalized Weyl inventory exclusion follows.
        banks=[a86[i]+top_packets(C[i]) for i in range(2)]
        iv=A.load(INVENTORY)['inventory']
        cand=[]
        for d in iv:
            h=tuple(d['highest_weight'])
            if h[0]!=4 or h[1]<2 or h==(4,2,0,0,0):continue
            w0=B8.ew(tuple(2*u for u in h))
            n=sum(len(f.poly.get(w0-v,())) for v in f.geo['vweights'])
            if n>13000:continue
            pr=[sum(B8.weight_multiplicity(h,w)*(len(q)+len(e)) for _,_,w,q,e,_ in pp) for pp in banks]
            if any(pr):cand.append(dict(**d,highest=''.join(map(str,h)),literal_right_slice=n,
                two_fold_support_proxy=pr,per_copy_proxy=sum(pr)/d['right_multiplicity']))
        cand.sort(key=lambda q:(q['per_copy_proxy'],sum(q['two_fold_support_proxy']),q['highest']))
        out['preflight']=cand
        save()
        for d in cand[:2]:
            if len(gain)==2:break
            h=tuple(d['highest_weight']); lab=d['highest']
            stage=('bind new Weyl native highest system',lab)
            root=Path(mkdtemp(prefix=f'p05-d9-direct-{lab}-'))
            copy2(solver(root),root/'solve')
            dest=root/lab;dest.mkdir()
            ob=dict(highest=lab,exact_character_reference=sha(INVENTORY),entry=d,
                    literal_cubic_trace_unit=33042)
            try:
                ff,e,_,nb=rd.high('symmetric_traceless',lab)
                assert ff.F.up==f.F.up and len(e)==d['left_multiplicity']
                ob['left_archived']=nb['E']
            except (KeyError,StopIteration):
                e,ee=B8.highest(f,h,d['left_multiplicity'],False,dest)
                ob['left']=ee
            rs,h0=B8.highest(f,h,d['right_multiplicity'],True,dest)
            assert h0['weight_size']==d['literal_right_slice']
            rs,nm=B8.orthogonal_highs(f,rs)
            nu=[projection_form(f,v,weyl(f,v)) for v in rs]
            assert nu==nm['unit_pivots'] and all(nu)
            ob.update(right_highest=h0,normalization=nm)
            ar=x.out.with_name(x.out.stem+f'-{lab}-binding.tgz')
            with taropen(ar,'w:gz') as gz:
                for fp in sorted(dest.glob('*')):gz.add(fp,arcname=f'{lab}/{fp.name}')
                gz.add(root/'compact.cpp',arcname='compact.cpp')
            ob['binding_sha256']=sha(ar)
            out.setdefault('new_bindings',[]).append(ob)
            save()
            stage=('two shared adjoints on a new frame',lab)
            new=[('weyl',lab,0,j) for j in range(len(rs))]
            B0=arm(h,e[0],rs,nu,new,C,np.zeros((2,len(new)),dtype=np.int64),lab)
            if B0 is None:break
            for j,k in enumerate(new):test(k,h,e[0],rs[j],nu[j],B0[:,j])
        V0=np.array([u[1] for u in gain],dtype=np.int64).reshape(-1,2).T
        rk=Q.B.minor(V0)
        ag=Q.B.minor(np.column_stack((V0,rho)))['rank']
        out.update(projected_matrix=V0.tolist(),projected_rank=rk['rank'],augmented_rank=ag,
                   pivot_rows=[86+i for i in rk['rows']],pivot_ids=[gain[i][0] for i in rk['cols']])
        if rk['rank']<ag:
            I=rk['rows'];J0=rk['cols']
            for k in range(2):
                if k in I:continue
                ell=np.eye(2,dtype=np.int64)[k]
                if I:ell[I]=(-V0[k,J0]@Q.T.inverse(V0[np.ix_(I,J0)]))%P
                if ell@rho%P:
                    assert not (ell@V0%P).any()
                    out['separator']=dict(weights=ell.tolist(),target=int(ell@rho%P))
                    break
        save()
        if not gain:return
        # Bind the raw new columns for independent literal substitution.
        mats=[];tops_new=[]
        for k,z in gain:
            h,e,vv,nu=norm_cache[k]
            stage=('new literal lift',k)
            top_i=list(range(42))
            lower_i=list(range(42,86))
            if k==D0:
                top_i=[u for u in top_i if u not in ii]
                lower_i.remove(83)
            pak,_=tw.packets(chart,top_i)
            di={k:i for i,k in enumerate(top_i)}
            pak=[(di[k],*q0) for k,*q0 in pak]
            ac=dict(id=k,upper={},lower={})
            out.setdefault('literal_lifts',[]).append(ac)
            v0,=read_literals(f,h,e,[vv],[nu],pak,top_i,ac['upper'],save)
            tt=np.zeros(42,dtype=np.int64);tt[top_i]=v0
            if k==D0:
                tt[ii]=Q.T.inverse(V[:,ii])@(np.array(cached[0])-V@tt)%P
                assert np.array_equal(V@tt%P,cached[0])
            di={k-42:i for i,k in enumerate(lower_i)}
            pak=[(di[i],*t) for i,*t in raw_lower if i in di]
            v1,=read_literals(f,h,e,[vv],[nu],pak,lower_i,ac['lower'],save)
            dr=np.zeros(44,dtype=np.int64)
            dr[[i-42 for i in lower_i]]=v1
            if k==D0:
                w0=np.array(direct['lower_weights'],dtype=np.int64)
                assert w0[-1]==1
                dr[41]=(direct['lower'][0]['direct_raw']-w0@dr[:42])%P
            dz=(z-W[:,:44]@dr+C@tt)%P
            v1=np.r_[dr,dz]
            assert np.array_equal(W@v1%P,(z+C@tt)%P)
            mats.append(v1);tops_new.append(tt)
        UU=np.asarray(tops_new,dtype=np.int64).T
        DD=np.asarray(mats,dtype=np.int64).T
        assert np.array_equal(W@(DD-R@Q.T.inverse(U)@UU)%P,V0)
        out.update(materialized_upper=UU.tolist(),materialized_lower=DD.tolist())
        def verify(rr,js):
            I=list(range(44))+[44+i for i in rr]
            B0=np.block([[U,U@T%P,UU[:,js]],[R[I],E[I],DD[np.ix_(I,js)]]])
            target=np.r_[y[:86],y[86+np.array(rr)]]
            x1=Q.T.inverse(B0)@target%P
            assert np.array_equal(B0@x1%P,target)
            u=J.determinant(B0,P)
            assert u==55898*J.determinant(V0[np.ix_(rr,js)],P)%P
            return u,x1,target
        ids=[k for k,_ in gain]
        s=next((i for i,z in enumerate(V0[0]) if z),None)
        if s is not None:
            u,v,t=verify([0],[s])
            out['natural87']=dict(unit=u,ids=tops+piv+[ids[s]],verified_substitution=t.tolist(),coefficients=v.tolist())
        if rk['rank']==2:
            u,c0,tar=verify([0,1],[0,1])
            T1=np.column_stack((T,Q.T.inverse(U)@UU%P))
            E1=np.column_stack((E,DD))
            out['natural88']=dict(unit=u,ids=tops+piv+ids,top_ids=tops,kernel_ids=piv+ids,tau=T1.tolist(),
                                  corrected_kernel=((E1-R@T1)%P).tolist(),top_matrix=U.tolist(),
                                  btop=c0[:42].tolist(),kernel_coefficients=c0[42:].tolist(),
                                  literal_full_substitution=True,product=tar.tolist(),
                                  raw_cache=[(k,v) for k,v in raw.items() if k not in ids]+[(k,DD[:,j].tolist()) for j,k in enumerate(ids)])
        elif rk['rank']==ag:
            I=rk['rows'];J0=rk['cols']
            u,c0,tar=verify(I,J0)
            G=np.block([[X[:42],UU[:,J0]],[X[42:],DD[:,J0]]])
            fit=G@c0%P
            assert np.array_equal(fit,y[:88])
            out['modular_full_fit']=dict(coefficients=c0.tolist(),product=fit.tolist(),exact_claim=False)
    except (*ERRORS,CalledProcessError) as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
    save()


if __name__=='__main__':
    main()
