#!/usr/bin/env python3
"""One bounded D=row0-row4 test and one exact theta-nine holdout."""
from functools import lru_cache
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json

import numpy as np
import p05_full32_metric_theta_nine_block as B

W=B.W
PRIOR="bd2bb11f28df75c76993549d6fcb24acbde9a19525a0ded91dcaef0f3de3833f"
COMP="6f931acbb98a6a99d8dfe4a46eea11722f8bbeb7d2c22860c4b373f2522e3d6f"


def phase(A,C):
    return (-1)**sum((C&((1<<j)-1)).bit_count() for j in W.word(A))


def gaussian(a):
    return tuple(map(Q,a))


def exact_solve(A,y):
    # These rows have a common Gaussian unit; use the real component after
    # it is removed and verify on the literal unreduced Gaussian rows.
    rows=[]
    for a,b in zip(A,y):
        assert all(not x[0] for x in (*a,b)) or all(not x[1] for x in (*a,b))
        k=1 if any(x[1] for x in (*a,b)) else 0
        rows.append([Q(x[k]) for x in (*a,b)])
    n=len(A[0])
    ids=list(range(len(rows)))
    piv=[]
    for k in range(n):
        j=next(i for i in range(k,len(rows)) if rows[i][k])
        rows[k],rows[j]=rows[j],rows[k]
        ids[k],ids[j]=ids[j],ids[k]
        v=rows[k][k];piv.append(v)
        rows[k]=[x/v for x in rows[k]]
        for j in range(len(rows)):
            if j==k:continue
            z=rows[j][k]
            rows[j]=[a-z*b for a,b in zip(rows[j],rows[k])]
    assert all(not any(x) for x in rows[n:])
    u=[r[-1] for r in rows[:n]]
    assert all(dot(a,u)==b for a,b in zip(A,y))
    # det of minor in recorded pivot row order, after removing row phases.
    from math import prod
    d=prod(piv)
    assert d
    return u,ids[:n],d


def dot(a,b):
    v=W.ZERO
    for x,y in zip(a,b):
        v=W.add(v,W.sm(y,x))
    return v


class Cheap:
    def __init__(self,r):
        self.r=r
        C=r.s.C
        K={W.mask((i,j)):W.one(C[i,j]) for i,j in combinations(range(32),2) if C[i,j]}
        self.K2=W.wedge(K,K)
        # Canonical dual metric slot: only diagonals are nonzero here.
        eta=[-1]+[1]*10
        trace=[4*eta[i] if i==j else 0 for i,j in B.S.SYMS]+[0]*165
        self.input=(np.array(trace,dtype=np.int64),r.s.y)
        spin=(r.s.G[0]-r.s.G[1])[:,B.V]
        assert list(np.flatnonzero(spin))==[5] and spin[5]==2
        self.direction=5
        self.work=0

    @lru_cache(None)
    def matrix(self,s,j):
        return self.r.mat(s,j,self.direction)

    @lru_cache(None)
    def eval(self,path,w,seed,use):
        if not w:
            y=self.input[seed] if not use else np.zeros(B.B,dtype=np.int64)
            return y,np.zeros(B.B,dtype=np.int64),int(abs(y).max())
        re=im=0
        bound=0
        for i,j in enumerate(w):
            ww=w[:i]+w[i+1:]
            M,N,x,y=self.r.matrix(path[-1],j)
            u,v,b=self.eval(path[:-1],ww,seed,use)
            terms=[(M,N,x+y,u,v,b)]
            if path[-1] not in B.LINEAR and use:
                L=self.matrix(path[-1],j)
                u,v,b=self.eval(path[:-1],ww,seed,False)
                terms.append((L,None,self.r.rowbound(L),u,v,b))
            for M,N,x,u,v,b in terms:
                bound+=x*b
                if bound>=2**62:
                    u=u.astype(object);v=v.astype(object)
                    if not np.isscalar(re):re=re.astype(object);im=im.astype(object)
                R=M@u;I=M@v
                if N is not None:R-=N@v;I+=N@u
                self.work+=M.size*(2 if N is None else 4)
                assert self.work<5_000_000_000
                re=re+(-1)**i*R
                im=im+(-1)**i*I
        return re,im,max(self.r.maxabs(re),self.r.maxabs(im))

    def c(self,m,seed):
        v=W.ZERO
        for k,c in self.K2.items():
            if m&k!=k:continue
            w=W.word(m^k)
            assert len(w)==6
            for p in B.S.STEPS:
                u,b,_=self.eval(p,w,seed,True)
                value=(int(u[0]),int(b[0]))
                v=W.add(v,W.sm(2*phase(k,m^k)*B.weight(p)[1],W.mul(c,value)))
        return v

    def d(self,w,seed):
        out=W.ZERO
        for j,a in ((16,W.ONE),(18,W.II)):
            assert j not in w
            m=W.mask((*w,j))
            s=(-1)**((m&((1<<j)-1)).bit_count())
            out=W.add(out,W.sm(s,W.mul(a,self.c(m,seed))))
        return out


def candidate_types():
    ret=[]
    for a in range(4):
        for b in range(a+1):
            weights=list(range(-2*(a-b),2*(a-b)+1,4))
            if 2 in weights: ret.append((a,b,0,0,0))
    assert ret==[(1,0,0,0,0),(2,1,0,0,0),(3,0,0,0,0),(3,2,0,0,0)]
    return ret


def main():
    B.S.bind()
    f=B.S.D.R.DIR/"p05_full32_metric_theta_nine_block-20261203.json"
    assert sha256(f.read_bytes()).hexdigest()==PRIOR
    comp=f.with_name("p05_full32_metric_closed_source-20261203.json")
    assert sha256(comp.read_bytes()).hexdigest()==COMP
    receipt=json.loads(f.read_text())
    words=[tuple(a["word"]) for a in receipt["rows"]]
    source=[gaussian(a["prescribed"]) for a in receipt["rows"]]
    small=[[gaussian(a[k]) for k in ("C22","C013")] for a in receipt["rows"]]
    Dsource=W.add(source[0],W.neg(source[4]))
    assert Dsource==(Q(46,525),0) and small[0]==small[4]
    r=B.Read()
    read=Cheap(r)
    tests=[]
    for seed in range(2):
        v0=read.d(words[0],seed)
        v4=read.d(words[4],seed)
        D=W.add(v0,W.neg(v4))
        assert W.nz(D)
        vals=[v0 if i==0 else v4 if i==4 else read.d(w,seed) for i,w in enumerate(words)]
        tests.append(dict(D=B.stringify(D),full=[B.stringify(z) for z in vals]))
        for a,z in zip(small,vals):
            a.append(z)
    al,piv,det=exact_solve(small,source)
    assert al==list(map(Q,("-407801/1807142400","-34751/41274240","-207/42994","759/171976")))
    # Predeclare a support-only holdout; no source value used to choose it.
    C=B.primitives(r,"22")
    X=B.primitives(r,"013")
    hold=next(W.word(m) for m in sorted(C) if B.eligible(W.word(m)) and
              W.word(m)[:6] not in {w[:6] for w in words})
    assert hold not in words
    H=[C.get(W.mask(hold),W.ZERO),X.get(W.mask(hold),W.ZERO)]
    H.extend(read.d(hold,j) for j in range(2))
    yword=tuple(j for j in hold if j!=5)
    wanted=W.sm(-(-1)**hold.index(5),r.coefficient(list(B.paths()),yword)[0])
    fit=dot(H,al)
    resid=W.add(wanted,W.neg(fit))
    assert resid==(0,Q(18538,64491))
    # Archived eight compact generators were already checked. Complete
    # the Lie-generator set with two mixed planes, no top-chart replay.
    cov=B.S.covariance(r.s,[(0,2),(1,2)])
    print(json.dumps(dict(schema="p05-theta-nine-discriminator-v1",prior=PRIOR,
        domain_types=candidate_types(),candidates=[
            dict(id="Phi0-dual-Sym2:eta:K2-dlambda-Gamma2k-v",input="4 eta",**tests[0]),
            dict(id="Phi0-dual-Sym2:transverse:K2-dlambda-Gamma2k-v",input="4 Pi_T",**tests[1]),
        ],source_D=B.stringify(Dsource),common_coefficients=list(map(str,al)),
        pivot_rows=piv,phase_removed_det=str(det),
        full_checked_rows=words,holdout=dict(word=hold,prescribed=B.stringify(wanted),
             primitive_columns=[B.stringify(z) for z in H],prediction=B.stringify(fit),
             residual=B.stringify(resid),matches=not W.nz(resid)),
        mixed_lie_checks=cov,cofactor_dense_entry_work=read.work,
        scope="Four explicit columns, not a complete multiplicity-space evaluation."
    ),indent=2))


if __name__=="__main__":
    main()
