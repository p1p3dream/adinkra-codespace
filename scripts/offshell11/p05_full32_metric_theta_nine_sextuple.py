#!/usr/bin/env python3
"""Complete 364-row theta-nine slice by signed orbits and shared exact reads."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from time import monotonic
import json

import numpy as np

import p05_full32_metric_c10_vector_exact as X

V,B,W=X.V,X.B,X.W
S=V.S
RAD=(0,1,2,4,5,6)
ROWS=tuple(RAD+tuple(w) for w in combinations([i for i in range(16,32) if i not in (16,18)],3))
SEAL="6e389b459b7e6cca5fe6a1ecfe77f2b03775edd6483d263f30f7fc99e137c8b1"
MOD="956e09320ccd1d54d4812591425ef56cc969d7982718df57dd959886e3e6151e"
SRC=S.B


def maps(src):
    G,C=src.s.G,src.s.C
    one=np.eye(32,dtype=np.int64)
    gamma=[]
    for d in (0,2,4,6,8):
        for I in combinations(range(2,11),d):
            s=one.copy()
            for i in I:s=s@G[i]
            gamma.append((I,s))
    rot=[((),one)]
    planes=list(combinations(range(2,11),2))
    for (i,j),(k,l) in combinations(planes,2):
        if len({i,j,k,l})!=4:continue
        U=(one+G[i]@G[j])@(one+G[k]@G[l])
        if np.all(np.sum(abs(U),axis=0)==2) and not (U%2).any():
            rot.append(((i,j,k,l),U//2))
    out={}
    for d,U in rot:
        for I,V in gamma:
            A=V@U
            p=np.argmax(abs(A),axis=0)
            a=A[p,range(32)]
            if p[20]!=20 or {p[16],p[18]}!={16,18} or set(p[list(RAD)])!=set(RAD):continue
            if p[16]==16 and a[16]!=a[18]:continue
            if p[16]==18 and a[16]!=-a[18]:continue
            assert np.array_equal(A.T@A,one) and np.array_equal(A.T@C@A,C)
            assert np.array_equal(A@G[0],G[0]@A) and np.array_equal(A@G[1],G[1]@A)
            raw=np.einsum("ab,jbc,cd->jad",A,G,A.T)
            pm=[];sg=[]
            for J in raw:
                matches=[(i,s) for i in range(11) for s in (-1,1) if np.array_equal(J,s*G[i])]
                assert len(matches)==1
                i,s=matches[0];pm.append(i);sg.append(s)
            assert (pm[:2],sg[:2])==([0,1],[1,1]) and sorted(pm[2:])==list(range(2,11))
            out[tuple(map(int,p)),tuple(map(int,a))]=[d,I,pm,sg]
    assert len(out)==48
    return out


def mom_equivariance(src,ops):
    # Every nonzero entry is tested; signed permutations are bijective, so
    # equality on the nonzero support implies equality on the zero support.
    sym=SRC.S.SYMS
    tri=list(combinations(range(11),3))
    sb={q:i for i,q in enumerate(sym)}
    tb={q:i+66 for i,q in enumerate(tri)}
    a=src.fb_raw
    g=src.qfb_raw
    ia,ir,ic=np.nonzero(a); ja,jr,jc=np.nonzero(g)
    for (j,s),(_,_,v,t) in ops.items():
        p=np.array(j);h=np.array(s)
        R=np.array([32*v[i]+p[k] for i in range(11) for k in range(32)])
        F=np.array([t[i]*h[k] for i in range(11) for k in range(32)])
        D=[];Dsign=[]
        for i,k in sym:
            D.append(sb[tuple(sorted((v[i],v[k])))])
            Dsign.append(t[i]*t[k])
        for w in tri:
            z=tuple(v[i] for i in w)
            D.append(tb[tuple(sorted(z))])
            Dsign.append(prod(t[i] for i in w)*(-1)**sum(i>j for i,j in combinations(z,2)))
        D,Dsign=np.array(D),np.array(Dsign)
        assert np.array_equal(a[p[ia],R[ir],D[ic]]*h[ia]*Dsign[ic],a[ia,ir,ic]*F[ir])
        assert (jc<11).all()
        assert np.array_equal(g[p[ja],p[jr],np.array(v)[jc]]*h[ja]*np.array(t)[jc],g[ja,jr,jc]*h[jr])
    return [len(ia),len(ja)]


def prod(v):
    z=1
    for a in v:z*=a
    return z


def partition(ops):
    unseen=set(ROWS)
    result=[]
    while unseen:
        w=min(unseen);tags={w:1};todo=[w];zero=False
        for u in todo:
            for p,s in ops:
                v=tuple(p[i] for i in u)
                z=tuple(sorted(v))
                assert z in unseen
                sign=tags[u]*s[20]*prod(s[i] for i in u)*(-1)**sum(i>j for i,j in combinations(v,2))
                # The complex a-line character is ±1 or ±i, so its fourth
                # power is one. Spectator and exterior signs remain literal.
                if z not in tags:tags[z]=sign;todo.append(z)
                elif tags[z]!=sign:zero=True
        unseen-=set(tags)
        result.append((w,zero,sorted(tags.items())))
    assert len(result)==74 and sum(len(k) for _,z,k in result if z)==308
    return result


class Sparse(SRC.Read):
    def __init__(self):
        super().__init__();self.work=0

    @lru_cache(None)
    def prepared(self,s,j,k):
        A=self.mat(s,j,k)
        a,b=np.nonzero(A)
        return a,b,A[a,b],A.shape[0],self.rowbound(A)

    def apply(self,M,v):
        a,b,c,n,_=M
        self.work+=len(a)
        if self.work>5_000_000_000:raise RuntimeError(("sparse cofactor cap",self.work))
        z=np.zeros(n,dtype=v.dtype)
        np.add.at(z,a,c*v[b])
        return z

    @lru_cache(60000)
    def eval(self,path,w,seed=0,use=False):
        if not w:
            y=self.seed[seed] if not use else np.zeros(SRC.B,dtype=np.int64)
            return y,np.zeros(SRC.B,dtype=np.int64),self.maxabs(y)
        re=im=bound=0
        for i,j in enumerate(w):
            ww=w[:i]+w[i+1:];s=path[-1]
            islin=s in SRC.LINEAR
            M=self.prepared(s,j,-1 if islin else 16)
            N=None if islin else self.prepared(s,j,18)
            a,b,h=self.eval(path[:-1],ww,seed,use)
            terms=[(M,N,a,b,h)]
            if use and not islin:
                L=self.prepared(s,j,5)
                x,y,k=self.eval(path[:-1],ww,seed,False)
                terms.append((L,None,x,y,k))
            for R,J,x,y,k in terms:
                bound+=k*(R[4]+(J[4] if J else 0))
                if bound>=2**62:
                    x=x.astype(object);y=y.astype(object)
                    if not np.isscalar(re):re=re.astype(object);im=im.astype(object)
                u=self.apply(R,x)
                v=self.apply(R,y)
                if J:
                    u-=self.apply(J,y);v+=self.apply(J,x)
                re=re+(-1)**i*u
                im=im+(-1)**i*v
        return re,im,max(self.maxabs(re),self.maxabs(im))

    def read(self,path,w,seed,use):
        re,im,_=self.eval(path,w,seed,use)
        return W.sm(SRC.weight(path)[1],(int(re[0]),int(im[0])))

    def source(self,w):
        y=tuple(i for i in w if i!=5)
        val=W.ZERO
        for p in SRC.paths():val=W.add(val,self.read(p,y,0,False))
        return W.sm(-(-1)**w.index(5),val)

    def cheap(self,w,seed):
        out=W.ZERO
        for i,a in ((16,W.ONE),(18,W.II)):
            m=W.mask((*w,i))
            sign=(-1)**((m&((1<<i)-1)).bit_count())
            for k,c in self.K.items():
                if k&m!=k:continue
                y=W.word(m^k)
                s=2*sign*S.D.phase(k,m^k)
                for p in SRC.S.STEPS:
                    out=W.add(out,W.sm(s,W.mul(W.mul(a,c),self.read(p,y,seed,True))))
        return out

    def setup(self):
        C=self.s.C
        K={W.mask((i,j)):W.one(C[i,j]) for i,j in combinations(range(32),2) if C[i,j]}
        self.K=W.wedge(K,K)
        self.seed=(self.s.y,np.array([4*(-1 if i==0 else 1) if i==j else 0 for i,j in SRC.S.SYMS]+[0]*165))
        assert self.s.G[0,5,20]-self.s.G[1,5,20]==2


def exterior_shared(x,e,ps,path,rhs,nrows):
    needed,tree=V.paths_needed(type("PlanProxy",(),{"path":path}),rhs)
    # Descend each needed word once. At a node all descendants/rows share
    # the same sparse exterior polynomial and the same exact normalization.
    out=[(Q(0),Q(0)) for i in range(nrows)]
    moves=peak=0
    @lru_cache(32768)
    def ext(m,r):
        return X.ext(m,x.E[-V.ROOTS[r]])
    def dfs(j,v,live):
        nonlocal moves,peak
        peak=max(peak,live+len(v))
        if peak>V.MEM:raise RuntimeError(("shared exterior retained cap",peak,j))
        for p,c in rhs.get(j,{}).items():
            i,_,_,q=ps[p]
            out[i]=W.add(out[i],X.mul(c,X.dot(q,v)))
        for k in tree[j]:
            z={}
            r=path[k][2]
            for m,c in v.items():
                t=ext(m,r);moves+=len(t)
                if moves>V.CAP:raise RuntimeError(("shared exterior move cap",moves,k))
                for n,d in t.items():X.add(z,n,X.mul(c,d))
            dfs(k,z,live+len(v))
    dfs(0,e,0)
    return [W.sm(256,v) for v in out],dict(nodes=len(needed),moves=moves,peak=peak)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("work",type=Path)
    z=p.parse_args();start=monotonic()
    old=z.work/"receipt.json"
    assert V.L.digest(old)==MOD
    q=json.loads(old.read_text())
    d=SRC.S.D.R.DIR
    f=d/"p05_full32_metric_c10_vector_exact-20261203.json"
    assert V.L.digest(f)==SEAL
    exact=json.loads(f.read_text())
    labels,ys,cols=S.inputs()
    new=list(map(S.D.gaussian,exact["exact_col"]))
    al=list(map(S.D.gaussian,exact["exact_seven_row_membership"]["exact_combination_on_pivot_rows"]))
    old={w:(y,[c[i] for c in cols]+[new[i]]) for i,(w,y) in enumerate(zip(labels,ys))}
    src=Sparse();src.setup()
    ops=maps(src);equiv=mom_equivariance(src,ops)
    orbs=partition(ops)
    reps=[w for w,b,_ in orbs if not b and w not in old]
    print("certified orbits",len(orbs),"new representatives",len(reps),flush=True,file=__import__("sys").stderr)
    frame=V.Frame();x=X.Exact(frame)
    e=X.high(x,z.work/"22222","left",q["blocks"][0]["E"])
    r=X.high(x,z.work/"22222","right",q["blocks"][0]["R"])
    ps=x.packets(reps)
    path=[(B.ew(w),p,r) for w,p,r in q["first_nonzero"]["plan"]["selected_word_tree"]]
    wset={w for w,_,_ in path}
    assert all(w in wset or not B.weight_multiplicity((2,)*5,w) for _,w,_,_ in ps)
    rhs,right=X.r_read(x,r,ps,path)
    vv,left=exterior_shared(x,e,ps,path,rhs,len(reps))
    A=SRC.primitives(src,"22");D=SRC.primitives(src,"013")
    data=old.copy()
    for w,v in zip(reps,vv):
        data[w]=(src.source(w),[A.get(W.mask(w),W.ZERO),D.get(W.mask(w),W.ZERO),
                  src.cheap(w,1),src.cheap(w,0),v])
    result={}
    notes=[]
    for rep,zero,orb in orbs:
        if zero:y=W.ZERO;c=[W.ZERO]*5
        else:y,c=data[rep]
        for w,t in orb:
            yy=W.sm(t,y);cc=[W.sm(t,x) for x in c]
            val=W.ZERO
            for f,v in zip(cc,al):val=W.add(val,X.mul(f,v))
            result[w]=(yy,cc,W.add(yy,W.neg(val)))
            if w in old:assert (yy,cc)==old[w]
        notes.append(dict(rep=rep,zero=zero,members=[[w,t] for w,t in orb]))
    assert set(result)==set(ROWS)
    bad=[w for w in ROWS if W.nz(result[w][2])]
    cert=None
    if bad:
        # Quotient e_w-c_w M_piv^{-1}e_piv, with the prior exact pivot
        # matrix. The functional is over Q(i) and kills all five columns.
        w=bad[0];ids=exact["exact_seven_row_membership"]["pivot_rows"]
        c=result[w][1]
        orig=[cols[j] if j<4 else new for j in range(5)]
        # Solve transpose of pivot matrix against the new row.
        q=X.membership([[orig[k][i] for k in range(5)] for i in ids],c)
        weights=list(map(S.D.gaussian,q["exact_combination_on_pivot_rows"]))
        assert q["source_in_span"]
        delta=result[w][0]
        for i,v in zip(ids,weights):delta=W.add(delta,W.neg(X.mul(v,ys[i])))
        assert delta==result[w][2]!=W.ZERO
        cert=dict(word=w,prior_pivot_indices=ids,subtract_weights=[SRC.stringify(x) for x in weights],
                  value=SRC.stringify(delta))
    print(json.dumps(dict(schema="p05-theta-nine-sextuple-slice-v1",prior=SEAL,
      records=[dict(word=w,source=SRC.stringify(result[w][0]),
                    columns=[SRC.stringify(v) for v in result[w][1]],residual=SRC.stringify(result[w][2]))
               for w in ROWS],
      cases=len(ROWS),symmetry_generators=[ops[k] for k in ops],orbits=notes,
      momentum_intertwining_nonzeros_per_symmetry=equiv,new_representatives=reps,
      first_mismatch=cert,mismatches=len(bad),right=right,left=left,
      sparse_cofactor_ops=src.work,seconds=monotonic()-start),indent=2))


if __name__=="__main__":
    main()
