#!/usr/bin/env python3
"""One bounded diagonal simple-root projector on the raw direct-Weyl packets."""
from argparse import ArgumentParser
from collections import defaultdict, Counter
from functools import lru_cache
from math import factorial
from pathlib import Path
from time import monotonic
import gzip
import json
import resource
import numpy as np

from p05_full32_metric_d9_global_weyl_dual import (
    A,DOC,P,Q,N,L,context,sha,WeylFrame,Relations,Budget,
    LiteralWeyl,raw_packets,fold,compress,bind,ERRORS,weightE,weightR,LIVE,
)
from p05_full32_metric_b8_traceless_block import unpack,VK

TRACES='3dff45510c235a1a19777b5d248264148889216c440e705982a61a72642be07f'
PILOT='d467be78cd23081b0281985ef07db8d971f79a58269830e2defa48aafe71b2e8'
SEED='11d48a4fb1443a9d75d8e6f31bbbd52cfa18ffd96ecf86f6ea82ae6c570fe792'
CONTROL='005614061c986fa21297d4914aab12cf2b60060dbd1d6e56da52ce698b0547e8'
CARRY101='4d610c5bb9fd689ed560f8563ae74942b4db17cdfff826deed57d9200c58a90b'


def push(d,k,v):
    Q.B.push(d,k,int(v))


def pack(f,pk,wt):
    return fold(raw_packets(f,pk,wt),wt,0)


def scaled(q,c):
    return {j:k*c%P for j,k in q.items()} if c else {}


def digits(w,j):
    x=unpack(w)
    if j==4:return x[-1]
    t=x[j]-x[j+1]; assert t%2==0
    return t//2


def papply_cov(terms,cc,tag):
    out={}
    for z,q,e in terms:
        cc.meter(tag,len(q)*len(e))
        for m,b in e.items():
            for t,c in q.items():push(out,(m,t),z*b*c)
        if len(out)>LIVE:raise RuntimeError(('factored diagonal projected support cap',len(out)))
    return out


class Sl2:
    def __init__(self,f,T,j,cc):
        self.f=f;self.T=T;self.j=j;self.cc=cc
        r=Q.ROOTS[j]
        self.r=r
        sg,ts=bind(f)
        # These are Chevalley h weights, not the packed root labels.
        w=np.array([digits(q,j) for q in Q.WW],dtype=np.int64)
        E=f.F.roots[r]
        U=f.F.roots[-r]*pow(ts[j],-1,P)%P
        H=np.diag(w)%P
        assert np.array_equal((E@U-U@E)%P,H)
        assert np.array_equal((H@E-E@H)%P,2*E%P)
        assert np.array_equal((H@U-U@H)%P,-2*U%P)
        self.fnorm=pow(ts[j],-1,P)
        for s in (r,-r):
            z={}
            for i,c in f.polar.items():
                for k,x in f.vec_terms[s][i].items():push(z,k,c*x)
            assert not z
        v=[]
        for x in VK:
            if j==4:v.append(x[-1])
            else:v.append((x[j]-x[j+1])//2)
        # The ambient target has weight at most 16 in this string.
        lmax=int(sum(sorted(w.tolist(),reverse=True)[:8]))
        rmax=int(4*max(w)+2*sum(sorted(v,reverse=True)[:2]))
        lmin=int(sum(sorted(w.tolist())[:8]))
        rmin=int(4*min(w)+2*sum(sorted(v)[:2]))
        assert (lmin,lmax,rmin,rmax)==(-8,8,-8,8)
        self.proof=dict(root_index=j,root_weight=unpack(r),E_scale=1,F_scale=self.fnorm,
                        verified_three_Chevalley_identities_on_spin=True,
                        actual_fixed_curvature_polarization_for_both_roots=True,
                        left_exterior_weight_interval=[lmin,lmax],right_ambient_weight_interval=[rmin,rmax],
                        diagonal_weight_interval=[-16,16],maximum_E_power_at_weight_zero=8,
                        factorial_denominators=[factorial(i)*factorial(i+1)%P for i in range(9)])
        assert all(self.proof['factorial_denominators'])
        self.memo={}
    @lru_cache(maxsize=64000)
    def monomial(self,side,kind,k):
        r=self.r if kind==0 else -self.r
        if side=='R':
            v=Q.B.B.sym_act(k,self.f.spin_terms[r])
            return scaled(v,1 if kind==0 else self.fnorm)
        v=Q.B.B.ext_act(k,self.T.sp[r])
        return scaled(v,-1 if kind==0 else -self.fnorm)
    def linear(self,side,kind,p,tag):
        v={}
        for k,c in p.items():
            q=self.monomial(side,kind,k)
            self.cc.meter(tag,len(q))
            for a,b in q.items():push(v,a,b*c)
        return v
    def powers(self,side,kind,p,n):
        s=[p]
        sig=tuple(sorted(p.items()))
        a=(side,kind,sig)
        if a in self.memo:s=self.memo[a]
        for j in range(len(s),n+1):
            w=self.linear(side,kind,s[-1],'divided_power_literal_transitions') if s[-1] else {}
            s.append(scaled(w,pow(j,-1,P)))
        self.memo[a]=s
        return s[:n+1]
    def verify_functors(self,packs):
        r=[k for q,e in packs for k in q][:8]
        e=[m for q,e in packs for m in e][:8]
        out=[]
        for side,ks in [('R',r),('E*',e)]:
            for k in ks:
                p={k:1}
                a=self.linear(side,0,self.linear(side,1,p,'sl2_functor_checks'),'sl2_functor_checks')
                b=self.linear(side,1,self.linear(side,0,p,'sl2_functor_checks'),'sl2_functor_checks')
                for j,c in b.items():push(a,j,-c)
                w=sum(Q.WW[j] for j in k) if side=='R' else -weightE(k)
                z=digits(w,self.j)%P
                assert a==({k:z} if z else {})
            out.append(dict(side=side,checked=len(ks)))
        return out
    def series(self,packs):
        tx=[]
        for ip,(q,e) in enumerate(packs):
            Qs=self.powers('R',0,q,9);Es=self.powers('E*',0,e,9)
            assert not Qs[9] and not Es[9]
            for c,u in enumerate(Qs[:9]):
                if not u:continue
                for d,v in enumerate(Es[:9]):
                    if not v:continue
                    k=c+d
                    assert k<=8
                    cf=(-1)**k*pow(k+1,-1,P)%P
                    for a,(p1,e1) in enumerate(zip(self.powers('R',1,u,k),
                                                reversed(self.powers('E*',1,v,k)),strict=True)):
                        if p1 and e1:
                            tx.append((cf,p1,e1,ip,k,c,d,a,k-a))
        return tx
    def annihilation(self,vec):
        for j in (0,1):
            w={}
            for (m,k),z in vec.items():
                a=self.monomial('R',j,k);b=self.monomial('E*',j,m)
                self.cc.meter('projected_root_kernel_verification',len(a)+len(b))
                for s,c in a.items():push(w,(m,s),c*z)
                for s,c in b.items():push(w,(s,k),c*z)
            assert not w


def build(f,words,lw,lc):
    chart=DOC/'p05_full32_metric_top_chart-20261203.json'
    up,_=LiteralWeyl(f).packets(A.load(chart)['chart_rows'],range(42))
    low=N.E.packets(f,words)
    p=pack(f,low,lw)+pack(f,up,-lc%P)
    z,s=compress(p,None,emit=True,nrows=1,work_cap=Q.CAP)
    return [(dict(q),dict(e[0])) for w,q,e in s],z


def choose(f,T,packs,cc):
    quote=[]
    for i,r in enumerate(Q.ROOTS):
        active={}
        for t in (r,-r):
            for j,c in f.polar.items():
                for k,v in f.vec_terms[t][j].items():push(active,(t,k),c*v)
        if active:
            quote.append(dict(root=i,fixed_polar=False))
            continue
        cost=0
        for t in (r,-r):
            L=T.sp[t]
            R=f.spin_terms[t]
            for q,e in packs:
                # Count slot visits only, not a trial diagonal action.
                cost+=sum(sum(len(R[v]) for v in k) for k in q)
                cost+=sum(sum(len(L[b]) for b in Q.T.subsets(m)) for m in e)
                cc.meter('root_pricing_spin_and_mask_slots',4*len(q)+8*len(e))
        quote.append(dict(root=i,fixed_polar=True,measured_one_step_slot_bound=cost))
    return min((d for d in quote if d['fixed_polar']),key=lambda d:d['measured_one_step_slot_bound'])['root'],quote


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('prior',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert sha(a.prior)==TRACES and not a.out.exists()
    start=monotonic()
    cc=Budget(0)
    doc=dict(schema='p05-d9-one-verified-diagonal-sl2-projector-v1',prior_trace=TRACES,
             raw_parent=PILOT,raw_seed=SEED,retained_101=CARRY101,
             preserved_selected_crosses=400,prime=P,cap=Q.CAP,no_incidence_closure=True,
             no_physical_contractions=True)
    def save():
        doc.update(seconds=monotonic()-start,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                   charged=cc.used,meter=cc.note())
        p=a.out.with_suffix('.tmp')
        p.write_text(json.dumps(doc,indent=2,sort_keys=True)+'\n')
        p.replace(a.out)
    save()
    stage='raw packet recovery and matched seed'
    try:
        prev=DOC/'p05_full32_metric_d9_genuine_global_weyl_dual-20261204.json'
        assert sha(prev)==PILOT
        seed=prev.with_name(prev.stem+'-seed.json.gz')
        assert sha(seed)==SEED
        n=DOC/'p05_full32_metric_d9_literal_101_substitution-20261204.json'
        assert sha(n)==CARRY101
        car=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
        words,_,_,wr,_,_,_,R,_,U,_,_,W,C,r=context(car,100)
        lw=L[0]@W%P
        lc=L[0]@C%P
        assert L[0]@r%P==51509 and np.array_equal(C@U%P,W@R%P)
        f=WeylFrame()
        T=Relations(f)
        packets,cp=build(f,[words[i] for i in wr],lw,lc)
        cc.meter('literal_packet_compression',sum(cp['arithmetic_work']))
        assert len(packets)==61
        factor=papply_cov([(1,q,e) for q,e in packets],cc,'spin_only_seed_cross_terms')
        raw=json.loads(gzip.decompress(seed.read_bytes()))
        expected={}
        j0=min(f.polar)
        for (m,k),v in raw:
            q=(*k[:4],)
            assert k[-1] in f.polar
            if k[-1]==j0:expected[m,q]=v*pow(f.polar[j0],-1,P)%P
        assert len(raw)==len(factor)*len(f.polar)==285240 and factor==expected
        for (m,k),v in raw:
            assert v==factor[m,tuple(k[:4])]*f.polar[k[-1]]%P
            cc.meter('full_saved_seed_factor_checks',1)
        doc.update(raw_packets=61,checked_raw_seed_entries=len(raw),factored_spin_support=len(factor),
                   separated_curvature_entries=len(f.polar),used_folded_representative=False)
        del raw,expected
        stage='one-step pricing and actual Chevalley normalization'
        root,prices=choose(f,T,packets,cc)
        M=Sl2(f,T,root,cc)
        doc['root_prices']=prices
        doc['chevalley']=M.proof
        doc['actual_functor_commutators']=M.verify_functors(packets)
        save()
        stage='independent archived nonzero control and factored projection'
        off=DOC/'p05_full32_metric_d9_materialized_104_two_functionals-20261204.json'
        assert sha(off)==CONTROL
        u=next(v for v in A.load(off)['groups'] if v['highest']=='42200')
        u0=next(v for v in u['entries'] if v['row']==100)
        assert u0['values']==[33165] and u['native_norms']==[32948] and u0['literal_branch']['compared_nonzero']
        assert sha(off.with_name(off.stem+'-42200-row100-dots.json'))==u0['literal_dot_table']
        z,q=compress(pack(f,N.E.packets(f,[words[100]]),[1]),None,emit=True,nrows=1)
        small=[(dict(w),dict(v[0])) for j,w,v in q]
        c0=M.series(small)
        sc=papply_cov([x[:3] for x in c0],cc,'control_projected_pair_terms')
        assert sc
        M.annihilation(sc)
        doc['control']=dict(id=u['ids'][0],archive=CONTROL,raw_value=33165,native_norm=32948,
                            projected_spin_support=len(sc),killed_by_both_root_actions=True,
                            invariant_read_preserved_by_projection=True)
        stage='selected root factor paths before Cartesian expansion'
        terms=M.series(packets)
        cand=sum(len(z[1])*len(z[2]) for z in terms)
        doc['factored_price']=dict(divided_power_products=len(terms),candidate_spin_cartesian_terms=cand,
                candidate_full_tensor_terms=cand*len(f.polar),max_actual_E_order=max(z[4] for z in terms),
                nonzero_curvature_factor_kept_factored=True,work_before_expansion=cc.used)
        save()
        if cc.used+cand>Q.CAP:raise RuntimeError(('projected Cartesian spin price exceeds unchanged cap',cc.used,cand,Q.CAP))
        stage='projected spin tensor and one literal coefficient'
        X=papply_cov([x[:3] for x in terms],cc,'s1_projected_pair_terms')
        if not X:
            doc['verified_zero_factored_root_projection']=True
            save()
            return
        assert all(digits(weightE(m),root)==digits(sum(Q.WW[j] for j in k),root) for m,k in X)
        M.annihilation(X)
        (m,k),v=min(X.items())
        j0=min(f.polar)
        terms0=[]
        for z,q,e,ip,kk,c,d,a0,b0 in terms:
            prod=z*q.get(k,0)*e.get(m,0)%P
            if prod:terms0.append([ip,kk,c,d,a0,b0,prod])
        assert sum(t[-1] for t in terms0)%P==v
        g=dict(exterior_mask=m,right_key=(*k,j0),spin_coefficient=v,curvature_factor=f.polar[j0],
               full_coefficient=v*f.polar[j0]%P,all_nonzero_split_contributions=terms0)
        assert g['full_coefficient']
        doc.update(projected_spin_support=len(X),projected_full_tensor_support=len(X)*len(f.polar),
                   diagonal_h_zero=True,killed_by_both_selected_root_actions=True,nonzero_coefficient=g,
                   full_lorentz_invariant_witness=False)
        save()
    except ERRORS as e:
        doc['blocker']=dict(stage=stage,detail=repr(e))
        save()


if __name__=='__main__':
    main()
