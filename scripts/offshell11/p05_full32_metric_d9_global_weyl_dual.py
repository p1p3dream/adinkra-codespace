#!/usr/bin/env python3
"""Assemble the literal final Weyl covector and price its full Lorentz relation closure."""
from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from functools import lru_cache
from math import comb
from pathlib import Path
from time import monotonic
import gzip
import json
import resource
import numpy as np

from p05_full32_metric_d9_weyl32111_kernel_pairing import (
    A,DOC,P,Q,J,N,L,RAW101,context,sha,weyl,WeylFrame,B,Budget,fold,compress,
)
from p05_full32_metric_d9_panel100_103_two_functionals import LiteralWeyl,ERRORS,top_projection
from p05_full32_metric_d9_global_two_form_dual import Literal,weightE,weightR
from p05_full32_metric_b8_traceless_shapovalov import bind
from p05_full32_metric_d9_panel88_weyl_materialize import rebind
from p05_full32_metric_d9_panel83_grouped_cache import d9
from p05_full32_metric_d9_fold_64_66 import Dual

PRE='04fb7e8cd9018eca74d411ae33665f56aaeb7e11a20b39b41ea22ede514c785f'
RAW='005614061c986fa21297d4914aab12cf2b60060dbd1d6e56da52ce698b0547e8'
LIVE=2_000_000


class Relations(Literal):
    """Raw polynomial input and exterior output dual, plus pure/curvature trace columns."""
    def __init__(self,f):
        self.cr=defaultdict(list)
        for j,row in enumerate(f.curv_constraints):
            for k,c in row.items():self.cr[k].append((j,c))
        super().__init__(f)
    def br(self,k):
        (x,c),=weyl(self.f,{k:1}).items()
        b,z=self.f._rduals(x)
        assert c*z%P
        return b,c*z%P
    def trace(self,k):
        r={}
        for q,c in self.f.trace(k):Q.B.push(r,q,c)
        return r
    def tcol(self,tag,w):
        q={}
        if tag[0]==5:
            _,mu,j,s,k=tag
            orig={(*sorted((a,b,j)),s,k) for a,b in self.trace_pairs[mu]}
            rr=[(u,self.trace(u).get(tag,0)) for u in orig]
        else:
            t=tag[:-4]
            rr=[((*tag[-4:],j),c) for j,c in self.cr[t]]
        for k,c in rr:
            if not c:continue
            u,t=self.br(k)
            if weightR(self.f,u)==w:
                Q.B.push(q,u,c*pow(t,-1,P))
        return q


def covariance(T):
    f=T.f
    sg,_=bind(f)
    gam=f.F.Qgamma
    x=gam.reshape(11,-1)
    gamma_cols=Q.B.minor(x)['cols']
    xi=Q.T.inverse(x[:,gamma_cols])
    curv_checks=0
    dual_checks=0
    spin_checks=0
    keys=[(0,0,0,0,j) for j in range(1540)]
    bb=[]
    for a in keys:
        b,c=T.br(a)
        assert T.br(b)==(a,c)
        bb.append((b[4],c))
    assert len({a for a,_ in bb})==1540
    for i,r in enumerate(T.roots):
        X=f.F.roots[r]
        y=(X.T[None]@gam+gam@X[None]).reshape(11,-1)%P
        c=y[:,gamma_cols]@xi%P
        assert np.array_equal(c@x%P,y)
        # Curvature target actions induced by the verified literal vector
        # roots: exterior four for Bianchi, ordered tensor two for Ricci.
        v=f.geo['vector_root'][r]
        target={}
        def deriv(a):
            if a in target:return target[a]
            z={}
            d=a[1:]
            for j,e in enumerate(d):
                for u,b in v[e]:
                    s=(*d[:j],u,*d[j+1:])
                    if a[0]==6:
                        if len(set(s))!=4:continue
                        b*=(-1)**sum(s[k]>s[l] for k in range(4) for l in range(k+1,4))
                        s=tuple(sorted(s))
                    Q.B.push(z,(a[0],*s),b)
            target[a]=z
            return z
        for j,a in enumerate(f.curv_constraints):
            s={};t={}
            for u,c in f.vec_terms[r][j].items():
                for k,b in f.curv_constraints[u].items():Q.B.push(s,k,c*b)
            for u,c in a.items():
                for k,b in deriv(u).items():Q.B.push(t,k,c*b)
            assert s==t,('Weyl trace target action',i,j)
            curv_checks+=1
            lhs={}
            for u,c in f.vec_terms[r][j].items():
                k,d=bb[u];Q.B.push(lhs,k,c*d)
            k,c=bb[j]
            rho=sg[i%5] if i>=5 else pow(sg[i],-1,P)
            rhs={a:c*b*rho%P for a,b in T.vc[-r][k] if b%P}
            assert lhs==rhs,('Weyl curvature dual form',i,j)
            dual_checks+=1
        for a in ((0,0,0,0,0),(0,4,4,18,33),(16,20,20,26,772),(3,3,19,20,1539)):
            lhs={}
            for u,c in f.act(a,r).items():
                k,d=T.br(u);Q.B.push(lhs,k,c*d)
            b,c=T.br(a)
            rho=sg[i%5] if i>=5 else pow(sg[i],-1,P)
            rhs={k:c*v*rho%P for k,v in T.pre_right(b,-r).items() if v}
            assert lhs==rhs,('full polynomial raw dual',a,r)
            spin_checks+=1
    return dict(signed_simple_roots=10,all_gamma_target_matrix_identities=True,
                curvature_bianchi_and_ricci_covariance_columns=curv_checks,
                all_curvature_contravariant_adjoint_columns=dual_checks,
                mixed_slot_checks=spin_checks)


def sealed_control(f,T,wr,W,C,L1):
    hist=DOC/'p05_full32_metric_d9_materialized_104_two_functionals-20261204.json'
    assert sha(hist)==RAW
    d=A.load(hist)
    g=next(x for x in d['groups'] if x['highest']=='42200')
    col={a['row']:a['values'][0] for a in g['entries']}
    assert set(col)==set(range(104)) and g['ids']==[['weyl','42200',0,1]]
    r0=next(a for a in g['entries'] if a['row']==100)
    assert r0['literal_branch']['compared_nonzero'] and col[100]==33165
    dots=hist.with_name(hist.stem+'-42200-row100-dots.json')
    assert sha(dots)==r0['literal_dot_table']
    lo=int((L1@W%P)@np.array([col[j] for j in wr])%P)
    up=int((L1@C%P)@np.array([col[j] for j in range(42)])%P)
    assert lo==up==16875
    prev=d9('panel96_99_weyl_roster_tail')
    proof=A.load(prev)
    rd=Dual([],np.zeros((1,0),dtype=np.int64),lambda _:None,check_left=False).reader
    h,le,v,n=rebind(f,rd,proof,'42200',binding_stem=prev)
    assert n[1]==g['native_norms'][0]==32948
    # No physical contractions: test a literal one-step equivariance
    # relation on the already bound normalized highest pair.
    rho,ts=bind(f)
    def pair(q,x):
        return sum(c*v*x.get(b,0) for k,c in q.items() for b,v in [T.br(k)])%P
    assert pair(v[1],v[1])==n[1]
    for i,rr in enumerate(Q.ROOTS):
        l={};u={}
        for k,c in le[0].items():
            for b,v0 in Q.B.B.ext_act(k,f.F.down[i]).items():Q.B.push(l,b,c*v0)
        if not l:continue
        for k,c in v[1].items():
            for b,v0 in f.act(k,-rr).items():Q.B.push(u,b,c*v0)
        if not u:continue
        h0=Q.B.unpack(sum(Q.WW[j] for j in Q.T.subsets(next(iter(le[0])))))
        a=(h0[-1] if i==4 else (h0[i]-h0[i+1])*pow(2,-1,P))%P
        gram=rho[i]*ts[i]*a%P
        if not gram:continue
        assert pair(u,u)==n[1]*gram%P
        m=min(l)
        # I(F v) and F I(v) on the one-dimensional weight step.
        first=pair(u,u)*pow(n[1]*gram%P,-1,P)*l[m]%P
        second=pair(v[1],v[1])*pow(n[1],-1,P)*l[m]%P
        assert first==second and first
        return dict(id=g['ids'][0],raw_natural_row100=col[100],native_norm=n[1],
                    nonzero_folded_lower=lo,nonzero_folded_top=up,corrected_zero=True,
                    signed_archive=sha(dots),no_physical_replay=True,root_index=i,
                    single_step_gram=gram,nonzero_opposite_relation_terms=[first,(-second)%P])
    raise AssertionError('No literal one-step control')


def raw_packets(f,pack,qstuff):
    out=[]
    for i,w,d,q,e,_ in pack:
        if not qstuff[i]:continue
        di,_,M,Mi=LiteralWeyl_cached(f).transport(w)
        assert di==d
        a=LiteralWeyl.poly(q,Mi); b=LiteralWeyl.exterior_covector(e,Mi)
        assert LiteralWeyl.poly(a,M)==q and LiteralWeyl.exterior_covector(b,M)==e
        out.append((i,w,w,a,b,()))
    return out


@lru_cache(maxsize=1)
def LiteralWeyl_cached(f):
    return LiteralWeyl(f)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('previous',type=Path)
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert sha(a.previous)==PRE and not a.out.exists()
    t=monotonic()
    c=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    words,y,rows,wr,tops,piv,raw,R,E,U,T,_,W,C,r=context(c,100)
    l=L[0]
    wl=[words[j] for j in wr]
    low=l@W%P;up=-l@C%P
    assert np.array_equal(C@U%P,W@R%P) and l@r%P==51509
    assert np.array_equal((np.r_[up,low]@y)%P,l@r%P)
    out=dict(schema='p05-d9-global-lorentz-dual-weyl-s1-v1',previous=PRE,carry=sha(c),prime=P,
             functional='corrected L1 only',s1_on_target=51509,mode='direct Weyl',preserved_selected_crosses=400,
             lower=low.tolist(),upper=up.tolist(),tensor_live_cap=LIVE,cap=Q.CAP)
    def save():
        out.update(seconds=monotonic()-t,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        p=a.out.with_suffix('.tmp')
        p.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        p.replace(a.out)
    save()
    stage='actual Weyl covariant module and transpose'
    try:
        f=WeylFrame()
        T0=Relations(f)
        weyl0=len(f.geo['V2'])
        assert weyl0==1540 and len(f.polar)==30
        out['module']=dict(left_dimension=comb(32,8),right_ambient_dimension=comb(34,3)*32*1540,
                           right_allowed_dimension=5632*32*1144,curvature_ambient=1540,weyl=1144,
                           right_constraints='cubic gamma trace, curvature Bianchi and Ricci',
                           genuine_map='Hom(R_ambient / B^{-1} trace^t,E) intertwiner',
                           relation='(X q) tensor e* - q tensor (e* composed with X)',
                           trace_annihilator='B^{-1} trace^t, in matched weight',
                           polarization=f.defining)
        out['covariance']=covariance(T0)
        stage='small archived signed Weyl control'
        out['control']=sealed_control(f,T0,wr,W,C,l)
        save()
        stage='literal weight-zero S1 assembly'
        cpath=DOC/'p05_full32_metric_top_chart-20261203.json'
        up0,_=LiteralWeyl_cached(f).packets(A.load(cpath)['chart_rows'],range(42))
        lo0=N.E.packets(f,wl)
        # Undo signed Weyl transport before folding to preserve the actual
        # ambient monomial. The archived full polarization has weight zero.
        raw_top=raw_packets(f,up0,up)
        raw_low=raw_packets(f,lo0,low)
        seed=fold(raw_top,up,0)+fold(raw_low,low,0)
        proof,src=compress(seed,None,emit=True,nrows=1,work_cap=Q.CAP)
        cc=Budget(sum(proof['arithmetic_work']))
        d={}
        for w,q,e in src:
            for a0,c0 in q:
                for k,z in f.polar.items():
                    j=(*a0,k)
                    for m,b in e[0]:
                        cc.meter('literal_tensor_insertions',1)
                        Q.B.push(d,(m,j),c0*z*b)
                        if len(d)>LIVE:raise RuntimeError(('raw literal seed live cap',len(d)))
        assert d
        assert all(weightE(m)==weightR(f,j) for m,j in d)
        f0=a.out.with_name(a.out.stem+'-seed.json.gz')
        f0.write_bytes(gzip.compress((json.dumps([(k,v) for k,v in sorted(d.items())],
                          separators=(',',':'))+'\n').encode(),mtime=0))
        out['literal_seed']=dict(raw_top_packets=len(raw_top),raw_lower_packets=len(raw_low),
                compressed=proof['shared_packets_after'],assembled_weight_zero_entries=len(d),
                charge=cc.used,raw_seed_payload=sha(f0),no_folded_weyl_substitution=True)
        save()
        stage='literal incoming root and constraint transpose'
        check=0
        tc=Counter()
        for X in list(d)[:12]:
            for i,rr in enumerate(T0.roots):
                for k,v in T0.eval_rel(X,rr).items():
                    assert T0.prec_rel(k,rr).get(X,0)==v
                    check+=1
                for k,v in T0.prec_rel(X,rr).items():
                    assert T0.eval_rel(k,rr).get(X,0)==v
                    check+=1
        for m,k in list(d)[:600]:
            q,c=T0.br(k)
            assert T0.br(q)==(k,c)
            for tag,w in T0.trace(q).items():
                if tc[tag[0]]>=12:continue
                assert T0.tcol(tag,weightE(m)).get(k,0)==w*pow(c,-1,P)%P
                tc[tag[0]]+=1
            if all(tc[i]>=12 for i in (5,6,7)):break
        out['local_transposes']=dict(signed_root_entries=check,projected_trace_examples=tc)
        save()
        stage='first bounded full incidence expansion'
        known=set(d); queue=deque(d); seen=set()
        obs=0; rs=0; ts=Counter()
        charge_before=cc.used
        def state():
            out['closure']=dict(known_weight_zero_rows=len(known),processed_rows=obs,still_queued=len(queue),
                   newly_exposed_rows=len(known)-len(d),observed_relation_columns=len(seen),
                   incoming_root_columns=rs,incoming_trace_columns=dict(ts),charge=cc.used,
                   charge_after_seed=cc.used-charge_before)
        try:
            while queue:
                x=queue.popleft()
                m,k=x
                for j,r0 in enumerate(T0.roots):
                    col0=T0.prec_rel(x,r0)
                    cc.meter('incoming_root_candidates',len(col0))
                    for u,v in col0.items():
                        key=(j,u)
                        if key in seen:continue
                        seen.add(key);rs+=1
                        col=T0.eval_rel(u,r0)
                        assert col.get(x,0)==v
                        cc.meter('actual_root_column_terms',len(col))
                        for t0 in col:
                            if t0 not in known:
                                known.add(t0);queue.append(t0)
                h,z=T0.br(k)
                for tag,v in T0.trace(h).items():
                    key=(10,m,tag)
                    if key in seen:continue
                    seen.add(key);ts[tag[0]]+=1
                    col=T0.tcol(tag,weightE(m))
                    assert col.get(k,0)==v*pow(z,-1,P)%P
                    cc.meter('actual_trace_column_terms',len(col))
                    for w0 in col:
                        zz=(m,w0)
                        if zz not in known:
                            known.add(zz);queue.append(zz)
                obs+=1
                if len(known)+len(seen)>LIVE:
                    raise RuntimeError(('literal full-incidence live cap',len(known),len(seen)))
                if obs%2048==0:state();save()
        except ERRORS as e:
            state()
            out['closure']['blocker']=repr(e)
        else:
            state()
        out['closure'].update(support_closed=not queue and 'blocker' not in out['closure'],
                              full_relation_identity_checked=False)
        save()
    except ERRORS as e:
        out['blocker']=dict(stage=stage,detail=repr(e))
        save()


if __name__=='__main__':
    main()
