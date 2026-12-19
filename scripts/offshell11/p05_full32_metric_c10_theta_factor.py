#!/usr/bin/env python3
"""Exact fixed-block test of six globally covariant Theta(v) factors."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from time import monotonic
import json
import numpy as np

import p05_full32_metric_c10_vector_fixed_block as J
import p05_full32_metric_theta_nine_sextuple as K
import p05_full32_nonminimal_metric_filtration_characters as F

X,S,V,W=J.X,J.S,J.V,J.W
D=K.SRC
FIT="ee59b310b87d7a9e126ccaf4741eb647f315eb9864df2e8318ffc6090c810072"
NEW="f63bf317248bbcbcbaeaa00adf2284df0bd63ae12ea92a6964c3686534a906f0"
ZERO=(0,0)


def widths():
    s=Counter(F.SIGNS);v=Counter({(0,)*5:1})
    for i in range(5):
        for b in (-2,2):v[tuple(b if j==i else 0 for j in range(5))]=1
    r3=F.subtract(F.symmetric(F.SIGNS,3),F.tensor(v,s))
    R=[Counter({(0,)*5:1}),s,F.subtract(F.symmetric(F.SIGNS,2),v),r3]
    res={}
    for j,r in enumerate(R):
        t=F.mul(F.exterior(F.SIGNS,12-j),r,j)
        for h in S.TYPES:res.setdefault(S.KEY(h),[]).append(F.mult(t,h))
    return {q:dict(lambda_tail=m,domain=m[-1],kernel=m[2]-m[1]+m[0],image=m[-1]-m[2]+m[1]-m[0]) for q,m in res.items()}


class Reads(K.Sparse):
    def __init__(self):
        super().__init__()
        self.setup()
        C,G=self.s.C,self.s.G
        self.Gk=G[0]-G[1]
        assert np.array_equal(C@C,-np.eye(32,dtype=np.int64))
        assert np.array_equal(self.Gk@C,2*np.diag([1]*16+[0]*16))
        self.K1={W.mask((i,j)):W.one(C[i,j]) for i,j in combinations(range(32),2) if C[i,j]}
        self.K2=W.wedge(self.K1,self.K1)
        self.p03=self.clifford()
        self.YC=[self.s.y,self.seed[1]]

    @lru_cache(65000)
    def cofactor(self,path,w,y,dir):
        if not w:
            a=self.YC[y] if dir<0 else np.zeros(D.B,dtype=np.int64)
            return a,np.zeros(D.B,dtype=np.int64),self.maxabs(a)
        re=im=bd=0
        for i,j in enumerate(w):
            ww=w[:i]+w[i+1:];s=path[-1]
            il=s in D.LINEAR
            M=self.prepared(s,j,-1 if il else 16)
            N=None if il else self.prepared(s,j,18)
            a,b,h=self.cofactor(path[:-1],ww,y,dir)
            T=[(M,N,a,b,h)]
            if not il and dir>=0:
                L=self.prepared(s,j,dir)
                H,I,K0=self.cofactor(path[:-1],ww,y,-1)
                T.append((L,None,H,I,K0))
            for M,N,a,b,h in T:
                bd+=h*(M[4]+(N[4] if N else 0))
                if bd>=2**62:
                    a=a.astype(object);b=b.astype(object)
                    if not np.isscalar(re):re=re.astype(object);im=im.astype(object)
                u=self.apply(M,a);v=self.apply(M,b)
                if N:
                    u-=self.apply(N,b);v+=self.apply(N,a)
                re=re+(-1)**i*u;im=im+(-1)**i*v
        return re,im,max(self.maxabs(re),self.maxabs(im))

    @lru_cache(30000)
    def d_y(self,m,y,j):
        w=W.word(m);assert len(w)==6
        out=ZERO
        for p in D.S.STEPS:
            a,b,_=self.cofactor(p,w,y,j)
            out=W.add(out,W.sm(D.weight(p)[1],(int(a[0]),int(b[0]))))
        return out

    def h(self,m,y):
        out=ZERO
        for k,s in self.K1.items():
            if k&m!=k:continue
            q=m^k
            for j in W.word(q):
                if j<16:continue
                v=q^(1<<j)
                pos=(v&((1<<j)-1)).bit_count()
                vec=self.Gk[:,j]
                ii=list(np.flatnonzero(vec))
                assert len(ii)==1
                i=int(ii[0]);r=int(vec[i])
                n=W.sm((-1)**pos*r*K.S.D.phase(k,q),self.d_y(v,y,i))
                out=W.add(out,W.mul(s,n))
        return out

    def trace(self,m,y):
        out=ZERO
        for k,s in self.K2.items():
            if k&m!=k:continue
            q=m^k
            for i in range(16):
                if q&(1<<i):continue
                pos=(q&((1<<i)-1)).bit_count()
                n=W.sm(2*(-1)**pos*K.S.D.phase(k,q),self.d_y(q|(1<<i),y,i))
                out=W.add(out,W.mul(s,n))
        return out

    def clifford(self):
        C,G=self.s.C,self.s.G
        a={16:W.ONE,18:W.II}
        @lru_cache(None)
        def gam(I):
            z=np.eye(32,dtype=np.int64)
            for j in I:z=z@G[j]
            return z
        def av(M):
            return W.lin([(int(M[16,j]),int(M[18,j])) for j in range(32)])
        def aa(M):
            return (int(M[16,16])-int(M[18,18]),int(M[16,18])+int(M[18,16]))
        def tt(M):
            assert np.array_equal(M.T,-M)
            return {W.mask((i,j)):W.one(M[i,j]) for i,j in combinations(range(32),2) if M[i,j]}
        A={};B={}
        for I in combinations(range(11),4):
            X0=sum((s*gam((i,*I)) for i,s in ((0,1),(1,-1)) if i not in I),
                   np.zeros((32,32),dtype=np.int64))
            f=aa(C@X0)
            if not W.nz(f):continue
            assert min(I)>1
            for m,z in av(C@gam(I)).items():W.push(A,m,W.mul(f,z))
            for j,i in enumerate(I):
                Y=I[:j]+I[j+1:]
                for m,c in W.wedge(av(C@G[i]),tt(C@gam(Y))).items():
                    W.push(B,m,W.sm((-1)**j,W.mul(f,c)))
        K3=W.wedge(self.K2,self.K1);K4=W.wedge(K3,self.K1)
        # q0 D9 for the raw two Gamma constructions (scaling recorded below).
        return W.interior(a,W.wedge(K4,A)),W.interior(a,W.wedge(K3,B))

    def read(self,w):
        if 5 not in w:return [ZERO]*6
        q=W.mask(tuple(i for i in w if i!=5))
        p=-(-1)**w.index(5)
        val=[W.sm(Q(-6*p,23),self.p03[0].get(q,ZERO)),W.sm(p,self.p03[1].get(q,ZERO))]
        for y in range(2):
            h=t=ZERO
            for j,s in ((16,W.ONE),(18,W.II)):
                assert not q&(1<<j)
                m=q|(1<<j)
                sg=p*(-1)**((q&((1<<j)-1)).bit_count())
                h=W.add(h,W.sm(sg,W.mul(s,self.h(m,y))))
                t=W.add(t,W.sm(sg,W.mul(s,self.trace(m,y))))
            val.extend((h,W.sm(Q(1,23),W.add(W.sm(-2,h),t))))
        return val


def linear(rows,y,piv):
    """Exact rank and first dual if inconsistent, preferring saved pivot rows."""
    n=len(rows[0]);order=list(piv)+[i for i in range(len(rows)) if i not in piv]
    nrows=len(order)
    A=[list(rows[i])+[y[i]] for i in order]
    L=[[W.ONE if i==j else ZERO for j in range(nrows)] for i in order]
    rank=0;chosen=[]
    for j in range(n):
        i=next((i for i in range(rank,nrows) if A[i][j]!=ZERO),None)
        if i is None:continue
        A[rank],A[i]=A[i],A[rank];L[rank],L[i]=L[i],L[rank]
        d=A[rank][j]
        A[rank]=[X.gauss_div(x,d) for x in A[rank]];L[rank]=[X.gauss_div(x,d) for x in L[rank]]
        for i in range(nrows):
            c=A[i][j]
            if i!=rank and c!=ZERO:
                A[i]=[W.add(x,W.neg(X.mul(c,v))) for x,v in zip(A[i],A[rank])]
                L[i]=[W.add(x,W.neg(X.mul(c,v))) for x,v in zip(L[i],L[rank])]
        chosen.append(j);rank+=1
    neg=next((i for i in range(rank,nrows) if A[i][-1]!=ZERO),None)
    dot=lambda a,b:sumz(X.mul(x,y) for x,y in zip(a,b))
    if neg is not None:
        v=[(i,c) for i,c in zip(order,L[neg]) if c!=ZERO]
        assert all(dot([c for i,c in v],[rows[i][j] for i,c in v])==ZERO for j in range(n))
        target=dot([c for i,c in v],[y[i] for i,c in v])
        assert target==A[neg][-1]
        return dict(rank=rank,augmented_rank=rank+1,source_in_span=False,
                    dual={str(i):D.stringify(c) for i,c in v},dual_value=D.stringify(target),pivot_columns=chosen)
    a=[ZERO]*n
    for i,j in enumerate(chosen):a[j]=A[i][-1]
    assert [dot(q,a) for q in rows]==y
    return dict(rank=rank,augmented_rank=rank,source_in_span=True,exact_coefficients=[D.stringify(t) for t in a],pivot_columns=chosen)


def sumz(v):
    x=ZERO
    for y in v:x=W.add(x,y)
    return x


def main():
    t=monotonic()
    d=D.S.D.R.DIR
    fit=d/"p05_full32_metric_c10_vector_dual_fit-20261203.json"
    fail=d/"p05_full32_metric_c10_inequivalent_sextuple-20261203.json"
    assert V.L.digest(fit)==FIT and V.L.digest(fail)==NEW
    f=json.loads(fit.read_text())
    words,y,CC,_,_,_,_=J.data()
    S.B.S.bind()
    r=Reads()
    rows=[r.read(w) for w in words]
    assert [q[1] for q in rows]==[q[1] for q in CC] # genuine C013 factor control
    ret=linear(rows,y,f["membership"]["pivot_rows"])
    neg=json.loads(fail.read_text())
    assert all(5 not in rr for rr,no,_ in neg["chosen_orbits"])
    assert all(r.read(w)==[ZERO]*6 for w in neg["reps"])
    print(json.dumps(dict(schema="p05-fixed-a-v-theta-factor-six-family-v1",prior=FIT,
        previous_zero_sector=NEW,full_D9_allowed_widths=widths(),words=words,
        candidates=["Theta projection of C22","C013","Theta K h_k Phi0(4eta)",
        "Theta projection of L_eta","Theta K h_k Phi0(4Pi_T)","Theta projection of L_PiT"],
        columns_by_row=[[D.stringify(x) for x in q] for q in rows],
        exact_source=[D.stringify(x) for x in y],prior_pivot_order=f["membership"]["pivot_rows"],
        result=ret,structurally_zero_no_theta5_orbit_rows=1092,sparse_ops=r.work,
        seconds=monotonic()-t),indent=2))


if __name__=="__main__":
    main()
