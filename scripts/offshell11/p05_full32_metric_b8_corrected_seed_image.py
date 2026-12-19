#!/usr/bin/env python3
"""Two genuine corrected B8 image columns in the sealed 42-row metric chart."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json

import numpy as np

import p05_full32_metric_closed_source as S

T,D,P,I=S.T,S.D,S.P,S.I
DEN=3448023220224000
SOURCE="6f931acbb98a6a99d8dfe4a46eea11722f8bbeb7d2c22860c4b373f2522e3d6f"


def trace(s):
    y=np.zeros(231,dtype=np.int64)
    for j,(a,b) in enumerate(S.SYMS):
        if a==b:y[j]=-1 if a==0 else 1
    s.y=y


def from_label(f,label):
    word,u,v=label
    W=(*word,u+16)
    return f(W,v+16) if v is not None else (f(W,16)+I*f(W,18))%P


class Exact:
    """Integer Gaussian contraction in scale 5*DEN before the -1/4 primitive."""
    def __init__(self,s):
        self.s=s

    @lru_cache(192)
    def arr(self,s,j,k=-1):
        obj=self.s
        if s in S.LINEAR:
            if s=="BFt":x=obj.BF[j].T
            elif s=="BF":x=obj.BF[j]
            else:x=obj.Qg[j]
        else:x=obj.raw[s][S.PAIR[tuple(sorted((j,k)))]]
        y=np.asarray(x,dtype=np.int64)
        if s=="HB":y=y*np.array([3]*11+[4]*55,dtype=np.int64)[:,None]
        r,c=np.nonzero(y)
        nz=[[] for _ in range(y.shape[0])]
        for i,j in zip(r,c):nz[i].append((int(j),int(y[i,j])))
        return nz

    @staticmethod
    def prod(M,v):
        return np.asarray([sum(x*v[j] for j,x in r) for r in M],dtype=object)

    @lru_cache(6000)
    def rec(self,p,w,v=-1):
        if not w:
            y=self.s.y.astype(object)
            if v>=0:y=np.zeros_like(y)
            return y,np.zeros_like(y)
        s=S.STEPS[p][len(w)-1]
        x=y=0
        for i,j in enumerate(w):
            q=w[:i]+w[i+1:]
            f,g=self.rec(p,q,v)
            sign=(-1)**i
            if s in S.LINEAR:
                M=self.arr(s,j)
                h,k=self.prod(M,f),self.prod(M,g)
            else:
                M,N=self.arr(s,j,16),self.arr(s,j,18)
                h=self.prod(M,f)-self.prod(N,g)
                k=self.prod(M,g)+self.prod(N,f)
                if v>=0:
                    V=self.arr(s,j,v)
                    f0,g0=self.rec(p,q)
                    h=h+self.prod(V,f0);k=k+self.prod(V,g0)
            x=x+sign*h;y=y+sign*k
        return x,y

    def F(self,w,v=-1):
        if v>=0 and v not in range(32):raise ValueError(v)
        a,b=self.rec(0,w,v)
        c,d=self.rec(1,w,v)
        return 5*int(a[0])-16*int(c[0]),5*int(b[0])-16*int(d[0])

    def column(self,label):
        word,u,v=label
        W=(*word,u+16)
        if v is not None:return self.primitive(W,v+16)
        x,y=self.primitive(W,16)
        z,t=self.primitive(W,18)
        return x-t,y+z

    def primitive(self,W,v):
        # Our column is the actual -K partial_v Phi/4, read in scale 20*DEN.
        ar=ai=0
        C=self.s.C
        for j in (16,18):
            if j in W:continue
            V=tuple(sorted((*W,j)))
            for h,k in combinations(range(8),2):
                c=int(C[V[h],V[k]])
                if not c:continue
                sg=-c*(-1)**(V.index(j)+h+k-1)
                x,y=self.F(tuple(q for l,q in enumerate(V) if l not in (h,k)),v)
                if j==18:x,y=-y,x
                ar+=sg*x;ai+=sg*y
        return ar,ai

    def target(self,W,v):
        x=y=0
        for h,j in enumerate(W):
            c=-4*(-1)**h*int(self.s.C[v,j])
            if c:
                a,b=self.F(W[:h]+W[h+1:])
                x+=c*a;y+=c*b
        return x,y


def gm(a,b):
    x,y=a;c,d=b
    return x*c-y*d,x*d+y*c


def ga(a,b):return a[0]+b[0],a[1]+b[1]
def gs(a,b):return a[0]-b[0],a[1]-b[1]
def gi(a):return -a[0],-a[1]
def red(a):return (a[0]+I*a[1])%P


def next_covariant(s,read,labels,rank):
    # A Lorentz-equivariant constructor on the *global* Φ0 polynomial;
    # no active-only primitive or projection into the closed target is used.
    if rank==1:
        gam=list(s.G)
        metric=[-1]+[1]*10
    elif rank==2:
        ij=list(combinations(range(11),2))
        gam=[s.G[i]@s.G[j] for i,j in ij]
        metric=[-1 if i==0 else 1 for i,j in ij]
    else:raise ValueError(rank)
    gamC=[s.C@g for g in gam]
    dmap=[[(int(c[0]),int(g[c[0],j])) for j in range(32)
           for c in (np.flatnonzero(g[:,j]),)] for g in gam]
    def top(W,v):
        value=0
        for a,lam in ((16,1),(18,I)):
            if a in W:continue
            U=tuple(sorted((*W,a)))
            posa=U.index(a)
            lookup={j:i for i,j in enumerate(U)}
            for g,sign,m in zip(gamC,metric,dmap):
                for j in np.flatnonzero(g[v]):
                    j=int(j)
                    if j not in lookup:continue
                    x=lookup[j]
                    for y,k in enumerate(U):
                        if x==y:continue
                        z,c=m[k]
                        q=tuple(t for u,t in enumerate(U) if u not in (x,y))
                        sg=(-1)**(posa+x+y-int(x<y))
                        value+=lam*sign*sg*int(g[v,j])*c*read.F(q,z)
        return value%P
    return [20*from_label(top,q)%P for q in labels]


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--workdir",type=Path,required=True)
    root=ap.parse_args().workdir
    root.mkdir(parents=True,exist_ok=False)
    S.bind()
    f=D.R.DIR/"p05_full32_metric_closed_source-20261203.json"
    c=D.R.DIR/"p05_full32_metric_top_chart-20261203.json"
    assert D.T.hfile(f)==SOURCE and D.T.hfile(c)==S.CHART
    src=json.loads(f.read_text())
    chart=json.loads(c.read_text())
    labels=chart["chart_rows"]
    st,sy=S.Source(),S.Source()
    trace(st)
    rt,ry=S.Read(st),S.Read(sy)
    Mt,My=[],[]
    for row in labels:
        for Q,ans in ((rt,Mt),(ry,My)):
            def val(W,v):
                return Q.row(W,v)[1]
            ans.append(20*from_label(val,row)%P)
    M=np.array([Mt,My],dtype=np.int64).T
    r=np.array([20*v[2]%P for v in src["chart"]["literal_target_candidate_residual_old_raw_scale"]],dtype=np.int64)
    assert not r[:7].any() and r[7]
    jrank,jrows,jcols,jdet=T.minor(M[:7,:])
    rank,rows,cols,det=T.minor(M)
    mr=np.column_stack((M,r))
    joined,jr,jc,jd=T.minor(mr)
    print(f"JM rank={jrank}; M rank={rank}; augmented rank={joined}",file=__import__("sys").stderr,flush=True)
    assert (jrank,rank,joined)==(2,2,3)
    assert len(jrows)==2

    # An exact annihilator, not only a good-prime row. The pivots are
    # nonzero in Q(i) because their good-prime minor is a unit.
    et,ey=Exact(st),Exact(sy)
    e=jrows+[7]
    Q=[[q.column(labels[k]) for q in (et,ey)] for k in e]
    for k,z in zip(e,Q):
        assert [red(a) for a in z]==M[k,:].tolist()
    (a,b),(c,d),(u,v)=Q
    nz=gs(gm(a,d),gm(b,c))
    L=[gs(gm(v,c),gm(u,d)),gs(gm(u,b),gm(v,a)),nz]
    for i in range(2):assert ga(ga(gm(L[0],Q[0][i]),gm(L[1],Q[1][i])),gm(L[2],Q[2][i]))==(0,0)
    assert red(nz)
    w,t,z=labels[7]
    rr=gs(ey.target((*w,t+16),z+16),Q[2][1])
    assert red(rr)==r[7]
    exact_sep=gm(nz,rr)
    assert red(exact_sep)

    # A literal new generator, not a census. Try the vector-gamma contraction
    # on the transverse seed first, then the same on trace, then rank-two.
    extra=None;holds=[]
    for k,which,s,Qread in ((1,"transverse",sy,ry),(1,"trace",st,rt),
                              (2,"transverse",sy,ry),(2,"trace",st,rt)):
        col=next_covariant(s,Qread,labels,k)
        rrk,rrrows,rrcols,dd=T.minor(np.column_stack((M,col)))
        holds.append(dict(gamma_rank=k,seed=which,rank=rrk))
        if rrk==3:
            rj,jr0,jc0,jd0=T.minor(np.column_stack((M,col))[:7,:])
            extra=dict(gamma_rank=k,seed=which,chart_column=col,rank=rrk,rows=rrrows,
                       columns=rrcols,ordered_minor=dd,diagonal_rank=rj,
                       diagonal_minor_rows=jr0,diagonal_minor_cols=jc0,
                       diagonal_ordered_minor=jd0,
                       convention="sum with Lorentz metric factors: (v^T C Γ θ) (Γθ)^a ∂_lambda_a Φ; rank two on unordered pairs")
            break
    print(json.dumps(dict(schema="p05-metric-corrected-b8-two-seed-span-v1",
        bound_corrected_source_sha256=SOURCE,bound_chart_sha256=S.CHART,
        scale="20*3448023220224000 times unrescaled source; columns of -K partial_v Φ0/4",
        prime=P,sqrt_minus_one=I,columns=["trace","transverse"],chart_M=M.tolist(),
        corrected_r=r.tolist(),J_rows=list(range(7)),
        diagonal_rank=jrank,diagonal_pivot_rows=jrows,diagonal_pivot_cols=jcols,diagonal_ordered_minor=jdet,
        rank=rank,pivot_rows=rows,pivot_cols=cols,ordered_minor=det,
        augmented_rank=joined,augmented_rows=jr,augmented_cols=jc,augmented_ordered_minor=jd,
        character_zero_span_upper_bound=2,diagonal_preserving_image_dimension=0,
        exact_gaussian_separating_rows=e,exact_gaussian_pivot_and_probe_entries=Q,
        exact_gaussian_separating_coefficients=L,exact_gaussian_separation_on_r=exact_sep,
        separation_mod_prime=red(exact_sep),tested_next_constructors=holds,next_independent=extra,
        scope="Exact exclusion for two-seed span only. No full B8 membership, angular replay or A6/Y5 changes."
    ),indent=2))


if __name__=="__main__":
    main()
