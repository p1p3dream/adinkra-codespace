#!/usr/bin/env python3
"""Literal signed two-form control and bounded closure of the global relation operator."""
from argparse import ArgumentParser
from collections import Counter, defaultdict, deque
from functools import lru_cache
from pathlib import Path
from time import monotonic
import json
import resource
import traceback

import numpy as np

from p05_full32_metric_d9_two_form_block_dual import (
    A,B,N,P,Q,ERRORS,inputs,alternative,F,Compressed,Budget,projection_form)
from p05_full32_metric_d9_fold_64_66 import Dual
from p05_full32_metric_d9_missing_q72 import old
from p05_full32_metric_d9_momentum_orbit_schur import fold
from p05_full32_metric_d9_shared_q_cross_preflight import compress
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose,transpose_action
from p05_full32_metric_b8_traceless_shapovalov import bind

SEAL='8669fc31eda843ece7c1de99ba20a50b55c65e9295f2b5962d59e1859cedbf67'
CONTROL=(F,'31100',0,2,'full')
LIVE=2_000_000


def weightE(m):
    return sum(Q.WW[j] for j in Q.T.subsets(m))


def weightR(f,k):
    return sum(Q.WW[j] for j in k[:4])+f.geo['vweights'][k[4]]


class Literal:
    def __init__(self,f):
        self.f=f
        self.roots=tuple(Q.ROOTS)+tuple(-r for r in Q.ROOTS)
        self.sp={}
        self.vc={}
        self.er={}
        for r in self.roots:
            z=[[] for j in range(32)]
            for i,v in enumerate(f.spin_terms[r]):
                for j,u in v:z[j].append((i,u))
            self.sp[r]=z
            self.er[r]=Q.B.B.mat_list(f.F.roots[r])
            z=[[] for row in f.vec_terms[r]]
            for i,d in enumerate(f.vec_terms[r]):
                for j,v in d.items():z[j].append((i,v))
            self.vc[r]=z
        self.trace_pairs=[
            [(a,b) for a in range(32) for b in range(a,32) if M[a,b]%P]
            for M in f.F.Qgamma]
        self.pre_right=lru_cache(maxsize=16000)(self.pre_right)
        self.br=lru_cache(maxsize=12000)(self.br)
        self.tcol=lru_cache(maxsize=6000)(self.tcol)
        self.trace=lru_cache(maxsize=12000)(self.trace)

    def trace(self,k):
        ret={}
        for a,c in self.f.trace(k):Q.B.push(ret,tuple(a[1:]),c)
        return ret

    def br(self,k):
        w=B.S.weyl(self.f,{k:1})
        assert len(w)==1
        (j,c),=w.items()
        t,d=self.f._rduals(j)
        assert c*d%P
        return t,c*d%P

    def tcol(self,x,w):
        mu,j,s,k=x
        ret={}
        for a,b in self.trace_pairs[mu]:
            u=(*sorted((a,b,j)),s,k)
            z=self.trace(u).get(x,0)
            if not z:continue
            v,d=self.br(u)
            if weightR(self.f,v)==w:
                Q.B.push(ret,v,z*pow(d,-1,P))
        return ret

    def pre_right(self,k,r):
        h=k[:3];v=k[3];x=k[4]
        co=Counter(h)
        a={}
        for j,m in co.items():
            at=h.index(j)
            for t,c in self.sp[r][j]:
                b=tuple(sorted((*h[:at],t,*h[at+1:])))
                Q.B.push(a,(*b,v,x),c*(m if t==j else co.get(t,0)+1))
        for t,c in self.sp[r][v]:Q.B.push(a,(*h,t,x),c)
        for t,c in self.vc[r][x]:Q.B.push(a,(*h,v,t),c)
        return a

    def eval_rel(self,x,r):
        m,k=x
        y={(m,t):c%P for t,c in self.f.act(k,r).items() if c%P}
        for i,c in Q.B.B.ext_act(m,self.sp[r]).items():
            Q.B.push(y,(i,k),-c)
        return y

    def prec_rel(self,x,r):
        m,k=x
        y={(m,t):c for t,c in self.pre_right(k,r).items()}
        for i,c in Q.B.B.ext_act(m,self.er[r]).items():
            Q.B.push(y,(i,k),-c)
        return y


def dual_form_check(L,hi):
    f=L.f
    M=np.asarray(f.F.Qgamma,dtype=np.int64)
    wf=M.reshape(11,-1)
    q=Q.B.minor(wf)
    assert q['rank']==11
    c=q['cols']
    J=Q.T.inverse(wf[:,c])
    # Literal covariance of the full pure-spinor trace determines the
    # target vector action without assuming a raw-basis sign.
    roots=[]
    esym=0
    bg,bt=bind(f)
    vec=np.zeros((55,55),dtype=np.int64)
    # Strip a literal spin-factor once to obtain the bivector part.
    v0=(0,0,0,0,0)
    vv,s0=L.br(v0)
    for j in range(55):
        w,s=L.br((*v0[:4],j))
        assert w[:4]==vv[:4]
        vec[j,w[4]]=s*pow(s0,-1,P)%P
    assert np.array_equal(vec,vec.T) and Q.B.minor(vec)['rank']==55
    for i,r in enumerate(L.roots):
        X=f.F.roots[r]
        t=(X.T[None]@M+M@X[None]).reshape(11,-1)%P
        a=t[:,c]@J%P
        assert np.array_equal(a@wf%P,t)
        k=i%5
        s=bg[k] if i>=5 else pow(bg[k],-1,P)
        def mat(rt):
            u=np.zeros((55,55),dtype=np.int64)
            for j,z in enumerate(f.vec_terms[rt]):
                for i,t in z.items():u[i,j]=t
            return u
        assert np.array_equal(mat(r).T@vec%P,s*vec@mat(-r)%P)
        roots.append(dict(simple_index=k,sign=1 if i<5 else -1,
                          trace_matrix_identity=True,adjoint_scalar=int(s),trace_action=a.tolist()))
    cnt=0
    for h in hi:
        y={}
        for v,c in h.items():
            q=L.trace(v)
            cnt+=len(q)
            for t,d in q.items():Q.B.push(y,t,c*d)
        assert not y
    # Check genuine-kernel covariance on actual monomials including
    # repeated symmetric slots and nontrivial spectator/vector labels.
    samples=[(0,0,4,16,3),(1,3,5,24,12),(15,16,16,23,30)]
    for r,z in zip(L.roots,roots,strict=True):
        A0=z['trace_action']
        for k in samples:
            q={}
            for b,v in f.act(k,r).items():
                for u,w in L.trace(b).items():Q.B.push(q,u,v*w)
            eq={}
            for (mu,j,sp,k0),v in L.trace(k).items():
                for i in range(11):Q.B.push(eq,(i,j,sp,k0),A0[i][mu]*v)
                for i,c in f.spin_terms[r][j]:Q.B.push(eq,(mu,i,sp,k0),c*v)
                for i,c in f.spin_terms[r][sp]:Q.B.push(eq,(mu,j,i,k0),c*v)
                for i,c in f.vec_terms[r][k0].items():Q.B.push(eq,(mu,j,sp,i),c*v)
            assert q==eq, ('trace covariance on full monomial',r,k)
            esym+=1
    return dict(roots=roots,all_bivector_adjoints=True,raw_highest_trace_work=cnt,
                checked_full_trace_monomials=esym,trace_rank_witness_cols=c,
                quotient='R / B^{-1} im(trace transpose), dual to literal trace kernel')


def control(f,hi,lo,words,W,out):
    h=tuple(map(int,CONTROL[1]))
    lit=Q.packets(f,True,words,literal=True)+Q.packets(f,False,words,literal=True)
    std=Q.packets(f,True,words)+Q.packets(f,False,words)
    assert len(lit)==len(std)
    G=Q.W.LiteralWeyl(f)
    move=0
    counts=Counter()
    for u,v in zip(lit,std,strict=True):
        i,w,_,q,e,_=u
        j,x,d,qd,ed,gs=v
        assert i==j and w==x
        ds,g,sp,spi=G.transport(w)
        assert gs==g and d==ds
        assert G.poly(q,sp)==qd and G.exterior_covector(e,sp)==ed
        # This also checks the exterior permutation signs on undo.
        assert G.poly(qd,spi)==q and G.exterior_covector(ed,spi)==e
        move+=len(q)+len(e)
        if move>Q.CAP:raise RuntimeError(('signed packet transport check cap',move))
        counts.update(gs)
    pk=[q for j,v in enumerate(W) for q in fold(std,v,j)]
    st,src=compress(pk,h,emit=True,nrows=2)
    pre=sum(st['arithmetic_work'])
    # Use one right descend on the compressed polynomial basis. Exterior
    # pullbacks are separate coordinates of the same normalized invariant.
    base=[(0,w,w,dict(q),{},()) for w,q,e in src]
    plan=Q.FactoredPlan(f,h,{u[2] for u in base})
    norm=projection_form(f,hi[2],B.S.weyl(f,hi[2]))
    assert norm==46389
    rhs,r=B.S.full_right(f,plan,hi[2],base,Q.CAP-pre-move)
    assert r['norm_inverse']==pow(norm,-1,P)
    done=pre+move+r['moves']
    checks=[]
    for i in (0,1):
        pk0=[(i,w,w,dict(q),dict(e[i]),()) for w,q,e in src]
        reduced={j:{k:c for k,c in v.items() if pk0[k][4]} for j,v in rhs.items()}
        y,r0=left_transpose(f,plan,[lo[0]],pk0,{j:u for j,u in reduced.items() if u},Q.CAP-done)
        done+=r0['moves']
        checks.append(dict(residue=y[0],left=r0))
    assert [q['residue'] for q in checks]==[56144,0]
    out.update(signed_controls=checks,control_norm=norm,control_right=r,control_preparation=pre,
               checked_transport_packets=len(lit),transport_check_entries=move,observed_generators=dict(counts),
               control_total_moves=done,control_abstract_gram_work=plan.work,
               same_invariant_normalization=True)
    return lit


def support_closure(L,lit,W,save,out):
    tick=monotonic()
    # Assemble untransported S. Each surviving q-poly factor is the
    # genuine full quadric source before its trace quotient.
    pk=fold(lit,W,0)
    s,src=compress(pk,None,emit=True,nrows=1)
    m0=sum(s['arithmetic_work'])
    cc=Budget(m0)
    out.update(global_preparation=s,global_started=True)
    save()
    cur={}
    for w,q,E in src:
        for t,c in q:
            for i,z in L.f.polar.items():
                k=(*t,i)
                for j,b in E[0]:
                    cc.meter('tensor_insertions',1)
                    Q.B.push(cur,(j,k),c*z*b)
                    if len(cur)>LIVE:raise RuntimeError(('literal S seed live cap',len(cur)))
    out['literal_seed']=dict(count=len(cur),raw_no_weyl_substitution=True,
                            total_ops=cc.used,assembly_seconds=monotonic()-tick)
    save()
    bad=next((x for x in cur if weightE(x[0])!=weightR(L.f,x[1])),None)
    assert cur and bad is None, ('seed not weight zero',bad)
    out['literal_seed']['all_weight_zero']=True
    save()
    test=0
    # Test both orientations of the relation transpose, producing
    # genuine incoming columns even when their keys are not in S.
    for x in list(cur)[:16]:
        for r in L.roots:
            y=L.eval_rel(x,r)
            for t,c in y.items():
                assert L.prec_rel(t,r).get(x,0)==c, ('forward adjoint comparison',x,t,r,c,L.prec_rel(t,r).get(x,0))
                test+=1
            z=L.prec_rel(x,r)
            for t,c in z.items():
                assert L.eval_rel(t,r).get(x,0)==c, ('reverse adjoint comparison',x,t,r,c,L.eval_rel(t,r).get(x,0))
                test+=1
    # Probe literal trace columns at observed coordinates before the
    # global closure; use the homogeneous projection of the raw trace
    # index, since the raw gamma index itself is not a weight basis.
    trace_tests=0
    out['literal_transpose_checks']=test
    save()
    for m,k in list(cur)[:4096]:
        t,c=L.br(k)
        assert L.br(t)==(k,c), ('contravariant inverse test',k,t,c,L.br(t))
        for tag,v in L.trace(t).items():
            assert L.tcol(tag,weightE(m)).get(k,0)==v*pow(c,-1,P)%P, ('trace transpose',m,k,t,tag)
            trace_tests+=1
        if trace_tests>=24:break
    assert test and trace_tests, ('no traced keys in tested raw support',test,trace_tests)
    out['literal_transpose_checks']=test
    out['projected_trace_transpose_checks']=trace_tests
    known=set(cur);rows=deque(cur)
    seen=set()
    new_r=new_t=0
    report=dict()
    def snap():
        report.update(known_weight_zero_rows=len(known),processed_rows=done,
                      queue=len(rows),unobserved_weight_zero_rows=len(known)-len(cur),relation_columns=len(seen),incoming_root_columns=new_r,
                      incoming_trace_columns=new_t,meter=cc.note(),counted_work=cc.used)
    done=0
    try:
        while rows:
            x=rows.popleft()
            m,k=x
            for i,r in enumerate(L.roots):
                C=L.prec_rel(x,r)
                cc.meter('incoming_root_neighbors',len(C))
                for u,value in C.items():
                    key=(i,u)
                    if key in seen:continue
                    seen.add(key)
                    new_r+=1
                    D0=L.eval_rel(u,r)
                    assert D0.get(x,0)==value
                    cc.meter('root_relation_output_entries',len(D0))
                    for v in D0:
                        if v not in known:
                            known.add(v);rows.append(v)
            t,c=L.br(k)
            for tag,value in L.trace(t).items():
                key=('trace',m,tag)
                if key in seen:continue
                seen.add(key);new_t+=1
                col=L.tcol(tag,weightE(m))
                assert col[k]==value*pow(c,-1,P)%P
                cc.meter('trace_relation_output_entries',len(col))
                for kk in col:
                    v=(m,kk)
                    if v not in known:
                        known.add(v);rows.append(v)
            done+=1
            if len(seen)+len(known)>LIVE:
                raise RuntimeError(('global closure live-entry cap',len(known),len(seen),LIVE))
            if done%2048==0:
                snap();out['closure']=report.copy();save()
    except ERRORS as e:
        report['blocker']=repr(e)
    snap()
    report.update(support_closed=not rows and 'blocker' not in report,
                  closure_only_no_relation_solve=True)
    out['closure']=report
    save()


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('out',type=Path)
    p.add_argument('--resume-global',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    tick=monotonic()
    d=Q.DOC/'p05_full32_metric_d9_genuine_two_form_sector_dual-20261203.json'
    assert N.W.digest(d)==SEAL
    alt,aa=alternative()
    v,_=old()
    W=np.asarray([v['reduced_functionals'][1],alt['s_functional']],dtype=np.int64)
    use=np.flatnonzero(np.any(W,axis=0))
    words,_=inputs()
    words=[words[42+j] for j in use]
    out=dict(schema='p05-d9-global-two-form-dual-validation-v1',prior=SEAL,
             unit75=aa['alternate_unit_75'],prime=P,control=CONTROL,control_directions=['q73','S'],
             scope='two-form full quadric only; no full or characteristic-zero image claim')
    def save():
        out.update(seconds=monotonic()-tick,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        u=a.out.with_suffix('.tmp')
        u.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        u.replace(a.out)
    D=Dual([],np.empty((0,0),dtype=np.int64),lambda _:None,check_left=False)
    f,l,h,nn=D.reader.high(*CONTROL[:2])
    L=Literal(f)
    save()
    lit=None
    if a.resume_global:
        previous=A.load(a.resume_global)
        assert previous['prior']==SEAL and [r['residue'] for r in previous['signed_controls']]==[56144,0]
        for k,v in previous.items():
            if k.startswith('control') or k.startswith('signed') or k in ('quotient_and_covariance',
                   'checked_transport_packets','transport_check_entries','observed_generators','same_invariant_normalization'):
                out[k]=v
        out['unchanged_control_not_replayed']=N.W.digest(a.resume_global)
        lit=Q.packets(f,True,words,literal=True)+Q.packets(f,False,words,literal=True)
    else:
        try:
            out['quotient_and_covariance']=dual_form_check(L,h)
        except ERRORS as ex:
            out['trace_validation_blocker']=repr(ex)
            save()
            raise
        save()
        try:
            lit=control(f,h,l,words,W[:,use],out)
        except ERRORS as e:
            out['signed_control_blocker']=repr(e)
        save()
    if lit is None:
        return
    try:
        support_closure(L,lit,W[1,use],save,out)
    except ERRORS as exc:
        out['global_preflight_blocker']=repr(exc)
        out['failure_trace']=traceback.format_exc()
    save()


if __name__=='__main__':
    main()
