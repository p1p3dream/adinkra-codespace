#!/usr/bin/env python3
"""Bounded exact simultaneous theta-nine source coefficients from full Phi_1."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import prod
import hashlib
import json
import numpy as np

import p05_full32_metric_theta_nine_source_row as W

S=W.S
A=S.A
F=352
B=231
G=66
V=20
OLD=(0,1,2,4,5,6,17,20,21)
# Physical D: downward blocks named as in the sealed zero-momentum circuit,
# plus all upward reachable S q_1 blocks. No cohomological projection here.
DOWN={
    "6B":[("5","BFt")], "5":[("4","J")],
    "4":[("3B","BF"),("3E","HF")],
    "3B":[("2","HB")], "3E":[("2","Qg")],
    "2":[("1","H2")], "1":[("0","H3")],
}
UP={"5":[("6B","Fbt")],"3B":[("4","Fb")],"2":[("3E","Qfb")]}
DIV=S.SIGNED_DIVISORS|{"Fbt":12,"Fb":-12,"Qfb":12}
LINEAR=S.LINEAR|{"Fbt","Fb","Qfb"}
FILES={
    "cuda/component_susy_gauge_polynomial.cu":
        "ecadf091459fe360a1dae6363b8144b90df758f05d38edfcae7d3435847d3ed0",
    "cuda/component_momentum_cubic_coherence.cu":
        "93da59d9de7e8a70d55b4dd6739194ce4c7b97c8a3f8887eca8fa76bd778b197",
    "cuda/component_reducibility_closure_homotopy.cu":
        "c5779b6f261f24bea36339e0e484d928834e62990c1fed74797608bc3a3bdf07",
    "docs/adynkra-11d-component-bv-pairing-proof-20260912.md":
        "fd2b66d9f467c8ea2cb3f76a981b500a77f8de2e7a6f3d44ec585002ec66194d",
}


def paths(node="6B",n=1):
    if node=="0":
        if not n:
            yield ()
        return
    for nxt,s in DOWN.get(node,[]):
        for tail in paths(nxt,n):
            yield (s,*tail)
    if n:
        for nxt,s in UP.get(node,[]):
            for tail in paths(nxt,n-1):
                yield (s,*tail)


def weight(path):
    tot=0
    ds=[]
    for s in path:
        tot+=1 if s in LINEAR else 2
        ds.append(tot)
    return ds,Q((-1)**(len(path)*(len(path)+1)//2),prod(ds)*prod(DIV[s] for s in path))


class Read:
    def __init__(self):
        self.s=S.Source()
        self.fb=A.load("component_susy_gauge_polynomial_v1",32+32*B*F*4,
                       (11,32,F,B),"<i4",b"QGAUGEP1")
        self.fb_raw=self.fb[0]-self.fb[1]
        self.qfb_raw=np.zeros((32,32,G),dtype=np.int64)
        for p,ps in ((0,1),(1,-1)):
            for j in range(11):
                if p!=j:
                    self.qfb_raw[:,:,j] += -3*ps*(self.s.G[p]@self.s.G[j]).T
        # In this archive F1 is reached with C Gamma^p (unlowered archive
        # gamma). This reads the correct derivative slots for slash k.
        assert all(np.array_equal(self.s.raw["H3"][S.PAIR[a,b],0,:],
                    -47520*(self.s.C@self.s.G)[:,a,b])
                   for a,b in ((16,16),(18,18),(0,0),(0,17),(15,15)))
        self.object_ops=0

    @lru_cache(None)
    def mat(self,s,j,k=-1):
        r=self.s
        if s in LINEAR:
            M={"BFt":r.BF[j].T,"BF":r.BF[j],"Qg":r.Qg[j],
               "Fbt":self.fb_raw[j].T,"Fb":self.fb_raw[j],"Qfb":self.qfb_raw[j]}[s]
        else:
            M=r.raw[s][S.PAIR[tuple(sorted((j,k)))]]
        M=M.astype(np.int64)
        if s=="HB":
            M*=np.array([3]*11+[4]*55)[:,None]
        return M

    @lru_cache(None)
    def matrix(self,s,j):
        A=self.mat(s,j) if s in LINEAR else self.mat(s,j,16)
        B=None if s in LINEAR else self.mat(s,j,18)
        return A,B,self.rowbound(A),self.rowbound(B)

    @staticmethod
    def rowbound(M):
        return 0 if M is None else int(abs(M).sum(axis=1).max())

    @staticmethod
    def maxabs(v):
        return max(abs(int(v.min())),abs(int(v.max())))

    @lru_cache(None)
    def evaluate(self,path,word):
        if not word:
            y=self.s.y
            return y,np.zeros_like(y),int(abs(y).max())
        assert len(path)==len(word)
        r=s=0
        bound=0
        for i,j in enumerate(word):
            left,right,oldbound=self.evaluate(path[:-1],word[:i]+word[i+1:])
            M,N,x,y=self.matrix(path[-1],j)
            newbound=(x+y)*oldbound
            bound+=newbound
            if bound>=2**62:
                self.object_ops+=1
                left=left.astype(object)
                right=right.astype(object)
                if not np.isscalar(r):
                    r=r.astype(object)
                    s=s.astype(object)
            R=M@left
            I=M@right
            if N is not None:
                R-=N@right
                I+=N@left
            r=r+(-1)**i*R
            s=s+(-1)**i*I
        return r,s,max(self.maxabs(r),self.maxabs(s))

    def coefficient(self,ps,word):
        total=(Q(0),Q(0))
        raw=[]
        for p in ps:
            Re,Im,_=self.evaluate(p,word)
            k=weight(p)[1]
            raw.append((int(Re[0]),int(Im[0])))
            total=W.add(total,W.sm(k,raw[-1]))
        return total,raw


def primitives(r,split):
    C,GG=r.s.C,r.s.G
    def slash(I):
        M=np.eye(32,dtype=np.int64)
        for j in I:
            M=M@GG[j]
        return M
    def av(M):
        return [(int(M[16,j]),int(M[18,j])) for j in range(32)]
    def aa(M):
        return (int(M[16,16])-int(M[18,18]),int(M[16,18])+int(M[18,16]))
    def two(M):
        assert np.array_equal(M.T,-M)
        return {W.mask((i,j)):W.one(M[i,j]) for i,j in combinations(range(32),2) if M[i,j]}
    a={16:W.ONE,18:W.II}
    K=two(C)
    K3=W.wedge(W.wedge(K,K),K)
    p={}
    for I in combinations(range(11),4):
        M=sum((w*slash((i,*I)) for i,w in ((0,1),(1,-1)) if i not in I),
              np.zeros((32,32),dtype=np.int64))
        f=W.sm(-1 if 0 in I else 1,aa(C@M))
        if not W.nz(f):continue
        assert min(I)>=2
        dim=2 if split=="22" else 1
        for u in combinations(range(4),dim):
            v=tuple(i for i in range(4) if i not in u)
            parity=(-1)**sum(a>b for a in u for b in v)
            A1=C@slash(tuple(I[i] for i in u))
            A2=C@slash(tuple(I[i] for i in v))
            if split=="22":
                x=W.wedge(W.lin([W.one(z) for z in A1[V]]),W.lin(av(A2)))
            else:
                x=W.wedge(W.wedge(W.lin([W.one(z) for z in C[V]]),W.lin(av(A1))),two(A2))
            for m,z in x.items():
                W.push(p,m,W.sm(parity,W.mul(f,z)))
    raw=W.wedge(W.wedge(K3,K) if split=="22" else K3,p)
    direct=W.interior(a,raw)
    if split=="22":
        diff={m:W.sm(4,c) for m,c in W.wedge(W.wedge(K3,W.lin(av(C))),p).items()}
        assert diff==direct and direct[W.mask(OLD)]==(-576,0)
    assert W.lin([W.one(z) for z in C[V]])=={1<<5:W.ONE}
    assert W.lin(av(C@(GG[0]-GG[1])))=={1<<16:(2,0),1<<18:(0,2)}
    return direct


def closure(r,ps,six):
    out=[]
    for add in (16,18,20,23):
        if add in six:continue
        w=tuple(sorted((*six,add)))
        q=m=W.ZERO
        for j,a in ((16,W.ONE),(18,W.II)):
            if j not in w:
                z=tuple(sorted((*w,j)))
                f=r.coefficient(ps,z)[0]
                q=W.add(q,W.sm((-1)**z.index(j),W.mul(a,f)))
            else:
                f=r.coefficient(S.STEPS,tuple(i for i in w if i!=j))[0]
                m=W.add(m,W.sm(-(-1)**w.index(j),W.mul(a,f)))
        assert W.add(q,m)==W.ZERO,(w,q,m)
        out.append(dict(word=w,q0_y8=stringify(q),M_k_y6=stringify(m)))
    return out

def eligible(w):
    return (len(w)==9 and len([i for i in w if i<16])==6 and
            5 in w and not {16,18}&set(w))


def mod(x):
    return (S.T.unit(Q(x[0])) + S.I*S.T.unit(Q(x[1])))%W.P


def stringify(x):
    return [str(c) for c in x]


def main():
    S.bind()
    assert all(hashlib.sha256((A.ROOT/f).read_bytes()).hexdigest()==h for f,h in FILES.items())
    r=Read()
    ps=list(paths())
    assert len(ps)==6 and all(len(p)==8 and weight(p)[0][-1]==12 for p in ps)
    control=(1,2,4,7,14,31)
    lo,_=r.coefficient(S.STEPS,control)
    assert mod(W.sm(3448023220224000,lo))==55714
    c=primitives(r,"22")
    b=primitives(r,"013")
    cand=[W.word(m) for m in sorted(c.keys()|b.keys()) if eligible(W.word(m))]
    words=[OLD,(0,1,2,4,5,6,17,20,23),(0,1,2,4,5,6,19,20,21),(0,1,2,4,5,6,19,20,23)]
    # The fifth row changes the radial pattern while retaining the old
    # primitive's nonzero value. The sixth permits an independent second
    # primitive quotient (these choices do not inspect Phi_1).
    def c_at(word0):
        return c.get(W.mask(word0),W.ZERO)
    def b_at(word0):
        return b.get(W.mask(word0),W.ZERO)
    words.append(next(w for w in cand if w[:6]!=OLD[:6] and W.nz(c_at(w))))
    def cross(w):
        return W.add(W.mul(c_at(OLD),b_at(w)),W.neg(W.mul(b_at(OLD),c_at(w))))
    words.append(next(w for w in cand if w[:6] not in {u[:6] for u in words} and W.nz(cross(w))))
    rows=[]
    for w in words:
        assert eligible(w)
        yword=tuple(i for i in w if i!=5)
        f,raw=r.coefficient(ps,yword)
        src=W.sm(-(-1)**w.index(5),f)
        rows.append((w,src,c_at(w),b_at(w),f,raw))
    sep=[]
    for i,j in combinations(range(len(rows)),2):
        x,y=rows[i],rows[j]
        m=W.add(W.mul(x[1],y[2]),W.neg(W.mul(y[1],x[2])))
        if W.nz(m):
            sep.append(dict(rows=[i,j],cross_minor=stringify(m),mod=mod(m)))
    a0=rows[0][1]
    scalar=W.sm(Q(-1,576),a0) if not sep else None
    rank_unit={}
    for cols in ((2,3),(1,2,3)):
        from p05_full32_metric_b8_scalar_seal import determinant
        for ix in combinations(range(len(rows)),len(cols)):
            mp=determinant(np.array([[mod(rows[i][j]) for j in cols] for i in ix],dtype=np.int64),W.P)
            if mp:
                rank_unit[str(cols)]=dict(rows=ix,unit=mp)
                break
    assert [z[1] for z in rows]==[
        (Q(73,1350),0),(0,Q(73,1350)),(0,Q(73,1350)),(Q(-73,1350),0),
        (Q(-317,9450),0),(0,Q(7,200))]
    assert [z[2] for z in rows]==[(-576,0),(0,-576),(0,-576),(576,0),(-576,0),W.ZERO]
    assert [z[3] for z in rows]==[(48,0),(0,48),(0,48),(-48,0),(48,0),(0,-48)]
    assert sep[0]["rows"]==[0,4] and sep[0]["cross_minor"]==["-8832/175","0"]
    det2=W.mul(rows[0][2],rows[5][3])
    det3=W.mul((Q(-8832,175),0),rows[5][3])
    assert det2==(0,27648) and det3==(0,Q(423936,175))
    assert mod(det2)==42164 and mod(det3)==58108
    print(json.dumps(dict(schema="p05-full32-metric-theta-nine-full-phi1-block-v1",prime=W.P,
       files=FILES,
       bound_archives=S.COMP|A.BINDS,pinned_derivative_slots=["1/2","-1/2"],transverse_metric_input="4 sum transverse diagonal",
       routing=[dict(path=p,internal_degrees=weight(p)[0],multiplier=str(weight(p)[1])) for p in ps],
       control_y6_gaussian=stringify(lo),object_operations=r.object_ops,
       rows=[dict(word=w,prescribed=stringify(s),C22=x,C013=y,phi1=stringify(f),raw_path_values=rr,
                  source_mod=mod(s),C22_mod=mod(x),C013_mod=mod(y))
             for w,s,x,y,f,rr in rows],
       cross_minors=sep,common_scalar=stringify(scalar) if scalar is not None else None,
       first_modular_nonzero_minors=rank_unit,
       exact_two_primitive_minor=stringify(det2),exact_augmented_three_minor=stringify(det3),
       two_primitive_support_on_same_slice=len(cand),
       second_primitive="K^3 Theta(v) sum_I F(k,I) sum_j (-1)^j (lambda C Gamma_{I_j} theta) (theta C Gamma_{I without I_j} theta / 2)",
       rows_M_free_with_Theta_support=3003*364,
       omitted_M_free_rows_with_Theta_support=3003*364-len(rows),
       closure_coefficients=closure(r,ps,(1,2,4,7,14,31)),
       scope="Finite simultaneous coefficient test only; all old top and lower freedoms retained."
    ),indent=2))


if __name__=="__main__":
    main()
