#!/usr/bin/env python3
"""Exact promotion of the saved C10 (22222;0,0) seven-row vector pair."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from itertools import combinations
from math import factorial,lcm,prod
from pathlib import Path
from time import monotonic
import json
import numpy as np

import p05_full32_metric_c10_vector_pairs as V

B,W,P,I=V.B,V.S.W,V.P,V.B.I
Z=(0,0)
ONE=(1,0)


def integer(z):
    a,b=int(z.real),int(z.imag)
    assert z==complex(a,b)
    return a,b


def units(table,k):
    out={}
    for z in table:
        q=integer(z)
        out[(q[0]+I*q[1])*pow(k,-1,P)%P]=q
    return out


def red(z,d=1):
    return (z[0]+I*z[1])*pow(d,-1,P)%P


def add(dst,k,x):
    if x==Z:return
    if k not in dst:dst[k]=x;return
    a,b=dst[k];c,d=x
    if a+c or b+d:dst[k]=a+c,b+d
    else:del dst[k]


def mul(x,z):
    a,b=x;c,d=z
    if not d:return a*c,b*c
    if not c:return -b*d,a*d
    return a*c-b*d,a*d+b*c


def ext(m,L):
    a={}
    for j in B.T.subsets(m):
        w=m^(1<<j)
        s=B.T.sign_insert(w,j)
        for k,c in L[j]:
            if w&(1<<k):continue
            ph=s*B.T.sign_insert(w,k)
            x,y=c
            add(a,w|(1<<k),(x*ph,y*ph))
    return a


def gaussian_rows(M):
    return [[(int(i),integer(M[i,j])) for i in np.flatnonzero(M[:,j])] for j in range(M.shape[1])]


def small(X,M,d=1):
    # Only used on bounded signed Clifford/torus matrices.
    assert np.max(abs(X))*d<2**24
    eq=np.array([red(integer(z*d),d) for z in X.ravel()],dtype=np.int64).reshape(X.shape)
    assert np.array_equal(eq,M)


class Exact:
    def __init__(self,f):
        self.f=f
        G=B.S.Source().G
        C=B.S.Source().C
        X=np.zeros((32,32),dtype=np.complex128)
        for b in (0,16):
            es=np.eye(16,dtype=np.complex128)
            J=[(G[i]@G[j])[b:b+16,b:b+16] for i,j in B.T.TORUS]
            for col,v in enumerate(B.T.SIGN):
                A=es.copy()
                for e,j in zip(v,J):A=(es-1j*e*j)@A
                j=int(np.flatnonzero(A.any(axis=0))[0])
                X[b:b+16,b+col]=A[:,j]
        Xi=X.conj().T/64
        assert np.array_equal(Xi@X,np.eye(32))
        small(X,f.F.X);small(Xi,f.F.Xi,16)
        gn=(X.T@C@X)
        small(gn,f.F.C)
        self.X,self.Xi=X,Xi
        self.norm=[(int(np.flatnonzero(gn[:,j])[0]),integer(gn[:,j][gn[:,j]!=0][0]/64))
                   for j in range(32)]
        self.ax=Xi@(np.eye(32)[:,16]+1j*np.eye(32)[:,18])
        small(self.ax,f.F.a,8)
        self.EYE=np.array([integer(z*16) for z in Xi[:,20]])
        self.QG=X.T@(C@G)@X
        small(self.QG,f.F.Qgamma)
        self.E={};self.R={};self.M={}
        vu=units([0,1,-1,1j,-1j],1)
        YA=f.geo["Y"]
        Y=np.array([complex(*vu[int(x)]) for x in YA.ravel()]).reshape(11,11)
        Yg=np.einsum("mi,mab->iab",Y,G)
        vecdim=Y.T@Y
        small(vecdim,YA.T@YA%P)
        for r in (*V.ROOTS,*(-x for x in V.ROOTS)):
            for i,j in combinations(range(11),2):
                M=Xi@(G[i]@G[j])@X
                M=np.where(np.subtract.outer(V.WW,V.WW)==r,M,0)
                if M.any():
                    M/=M[M!=0][0];break
            small(M,f.F.roots[r])
            D=np.zeros((11,11),dtype=np.complex128)
            vu2=units([0,1,-1,1j,-1j,2j,-2j,2,-2],1)
            for j,row in enumerate(f.geo["vector_root"][r]):
                for i,c in row:D[i,j]=complex(*vu2[c])
            Mr=X@M@Xi
            assert np.array_equal(Mr@Yg-Yg@Mr,np.einsum("si,sab->iab",D,Yg))
            self.M[r]=M
            self.E[r]=gaussian_rows(M)
            self.R[r]=gaussian_rows(D)
        u=np.eye(32,dtype=np.int64)
        for v in (3,4,5,8):u=u@G[v]
        U=Xi@u@X
        assert np.array_equal(U@U,np.eye(32))
        self.revS=tuple((i,complex(*c)) for ((i,c),) in gaussian_rows(U))
        Ur=np.diag([-1 if i in (3,4,5,8) else 1 for i in range(11)])
        rev=np.zeros((11,11),dtype=np.complex128)
        for j,(i,c) in enumerate(f.geo["weyl_vector"]):rev[i,j]=complex(*vu[c])
        assert np.array_equal(Ur@Y,Y@rev)
        self.revV=tuple((i,complex(*c)) for ((i,c),) in gaussian_rows(rev))
        self.dualS=tuple((i,complex(*c)) for i,c in zip(f.F.qp,[(1,0)]*32))
        assert all(c==64 for c in f.F.qs)
        self.dualV=tuple((i,complex(int(c if c<P//2 else c-P))) for i,c in f.vd)
        assert all(c.real==int(c.real) for i,c in self.dualV)
        self.polar={i:complex(*vu[c]) for i,c in f.polar.items()}
        assert np.array_equal(sum(c*Y[:,i] for i,c in self.polar.items()),[1,-1]+[0]*9)
        self.vargs=self.pack_arg()

    @lru_cache(15000)
    def r_act(self,k,r):
        f,w=k[:4],k[4]
        y={}
        for j,x in enumerate(f):
            for a,b in self.E[r][x]:
                t=(*sorted((*f[:j],a,*f[j+1:3])),f[3],w) if j<3 else (*f[:3],a,w)
                add(y,t,b)
        for i,c in self.R[r][w]:add(y,(*f,i),c)
        return y

    @lru_cache(15000)
    def dual(self,k):
        f=[self.revS[i] for i in k[:4]]
        a=[self.dualS[i] for i,c in f]
        i,d=self.revV[k[4]]
        j,c=self.dualV[i]
        dst=(*sorted(x for x,t in a[:3]),a[3][0],j)
        scale=prod(factorial(n) for n in Counter(k[:3]).values())*c*d*prod(t for j,t in f+a)
        return dst,integer(scale)

    def pack_arg(self):
        ax={i:integer(a*8) for i,a in enumerate(self.ax) if a}
        p={}
        from itertools import product
        for j,k,l in product(ax,repeat=3):
            for i,a in enumerate(self.EYE):
                if a.any():
                    add(p,(*sorted((j,k,l)),i),mul(mul(mul(ax[j],ax[k]),ax[l]),tuple(map(int,a))))
        assert {k:red(c,8192) for k,c in p.items()}==self.f.F.Ra(20)
        return p

    def ext_arg(self,w):
        ax={i:integer(a*8) for i,a in enumerate(self.ax) if a}
        t={1<<i:c for i,c in ax.items()}
        for j in w:
            n={}
            for m,c in t.items():
                for i in np.flatnonzero(self.Xi[:,j]):
                    i=int(i)
                    if m&(1<<i):continue
                    b=integer(self.Xi[i,j]*16)
                    add(n,m|(1<<i),W.sm(B.T.sign_insert(m,i),mul(c,b)))
            t=n
        out={}
        for m,c in t.items():
            dst=0
            for j in B.T.subsets(m):
                i,b=self.norm[j]
                c=W.sm(B.T.sign_insert(dst,i),mul(c,b));dst|=1<<i
            add(out,dst,c)
        assert {k:red(W.sm(2**21,c)) for k,c in out.items()}==self.f.F.Eadj(w)
        return out

    def packets(self,labels):
        g=V.L.LiteralWeyl(self.f)
        vs=units([0,1,-1,1j,-1j],1)
        q=defaultdict(dict)
        for k,c in self.vargs.items():q[sum(V.WW[i] for i in k)-2][k]=c
        out=[]
        for i,w0 in enumerate(labels):
            e=defaultdict(dict)
            for m,c in self.ext_arg(w0).items():e[sum(V.WW[k] for k in B.T.subsets(m))][m]=c
            for w in sorted(q.keys()&e.keys()):
                d,ops,M,Mi=g.transport(w)
                outq={}; oute={}
                rawq=q[w];rawe=e[w]
                for k,c in rawq.items():
                    a=[M[u] for u in k]
                    z=(*sorted(j for j,_ in a[:3]),a[3][0])
                    for j,x in a:c=mul(c,vs[x])
                    add(outq,z,c)
                for m,c in rawe.items():
                    dst=0
                    for j in B.T.subsets(m):
                        i1,cz=M[j]
                        b=vs[pow(cz,-1,P)]
                        c=W.sm(B.T.sign_insert(dst,i1),mul(c,b));dst|=1<<i1
                    add(oute,dst,c)
                mxq={k:red(c,8192) for k,c in outq.items()}
                mxe={k:red(W.sm(2**21,c)) for k,c in oute.items()}
                assert mxq==g.poly({k:red(c,8192) for k,c in rawq.items()},M)
                assert mxe==g.exterior_covector({k:red(W.sm(2**21,c)) for k,c in rawe.items()},M)
                r={}
                for k,c in outq.items():
                    for j,dv in self.polar.items():
                        t,b=self.dual((*k,j))
                        add(r,t,mul(c,mul(b,integer(dv))))
                out.append((i,d,r,oute))
        return out


def high(x,d,side,desc):
    base=d/("E.out" if side=="left" else "R.out")
    assert V.L.digest(base)==desc["output"]
    h=(2,2,2,2,2);w=B.ew(tuple(2*a for a in h))
    ids=V.exterior(w,h) if side=="left" else x.f.basis(w)
    s=units([0,1,-1,1j,-1j],1)
    row=list(map(int,base.read_text().splitlines()[2].split()))
    assert len(row)==len(ids)+1 and row[0]==desc["pivot_free"][0]
    v={k:s[a] for k,a in zip(ids,row[1:]) if a}
    assert v[ids[row[0]]]==ONE
    for r in V.ROOTS:
        Z={}
        for k,c in v.items():
            u=ext(k,x.E[r]) if side=="left" else x.r_act(k,r)
            for t,b in u.items():add(Z,t,mul(c,b))
        assert not Z
    if side=="right":
        Z={}
        for k,c in v.items():
            for a,b in combinations(range(3),2):
                for mu,mat in enumerate(x.QG):
                    d0=integer(mat[k[a],k[b]])
                    add(Z,(mu,k[3-a-b],k[3],k[4]),mul(c,d0))
        assert not Z
    return v


def dot(D,E):
    a=b=0
    for k,c in D.items():
        if k in E:
            x,y=mul(c,E[k]);a+=x;b+=y
    return a,b


def gg(x,v):
    z={}
    for k,c in v.items():
        p,d=x.dual(k)
        add(z,p,mul(c,d))
    return z


def solve(G,R):
    m=len(G);n=len(R[0])
    assert all(not x[1] for row in G for x in row)
    A=[[Q(x[0]) for x in g]+[Q(x[0]) for x in r]+[Q(x[1]) for x in r] for g,r in zip(G,R)]
    for j in range(m):
        k=next(k for k in range(j,m) if A[k][j])
        A[j],A[k]=A[k],A[j]
        q=A[j][j];A[j]=[x/q for x in A[j]]
        for i in range(m):
            if i!=j and A[i][j]:
                q=A[i][j];A[i]=[a-q*b for a,b in zip(A[i],A[j])]
    X=[list(zip(a[m:m+n],a[m+n:])) for a in A]
    for g,r in zip(G,R):
        assert all(tuple(sum(g[k][0]*X[k][j][i] for k in range(m)) for i in range(2))==r[j] for j in range(n))
    return X


def r_read(x,h,ps,path):
    wmap=defaultdict(list); by=defaultdict(list)
    for j,(w,p,g) in enumerate(path):wmap[w].append(j)
    nodes=set()
    for j,(_,w,_,_) in enumerate(ps):
        if w in wmap:by[w].append(j);nodes.update(wmap[w])
    p=type("PlanProxy",(),{"path":path})
    needed,tree=V.paths_needed(p,nodes)
    processed={}
    moves=live=peak=0
    def dfs(j,v):
        nonlocal moves,live,peak
        if j in nodes:
            processed[j]=v
            live+=len(v);peak=max(peak,live)
            if peak>V.MEM:raise RuntimeError(("exact right retained cap",peak,j))
        for n in tree[j]:
            r=-V.ROOTS[path[n][2]]
            out={}
            for k,c in v.items():
                z=x.r_act(k,r);moves+=len(z)
                if moves>V.CAP:raise RuntimeError(("exact right move cap",moves,n))
                for j,b in z.items():add(out,j,mul(c,b))
            dfs(n,out)
    dfs(0,h)
    result=defaultdict(dict)
    for w,pp in by.items():
        K=wmap[w]
        right=[processed[j] for j in K]
        G=[[dot(gg(x,v),z) for z in right] for v in right]
        assert G==list(map(list,zip(*G)))
        R=[[dot(ps[j][2],v) for j in pp] for v in right]
        for j,row in zip(K,solve(G,R)):
            for k,c in zip(pp,row):
                if c!=Z:result[j][k]=c
    return result,dict(work=moves,peak=peak,nodes=len(nodes))


def l_read(x,e,ps,path,rhs):
    d=lcm(*(c.denominator for q in rhs.values() for z in q.values() for c in z))
    q=defaultdict(dict)
    for j,R in rhs.items():
        for i,z in R.items():
            w,_,_,v=ps[i]
            dst=q[j].setdefault(w,{})
            z=(int(z[0]*d),int(z[1]*d))
            for m,c in v.items():add(dst,m,mul(z,c))
    lift=[gaussian_rows(x.M[-r].T) for r in V.ROOTS]
    p=type("PlanProxy",(),{"path":path})
    needed,_=V.paths_needed(p,rhs)
    work=peak=0
    ans=[Z]*7
    for j in sorted(needed,reverse=True):
        _,parent,r=path[j]
        z=q.pop(j,{})
        for i,u in z.items():
            if parent<0:
                ans[i]=W.add(ans[i],dot(u,e));continue
            dst=q[parent].setdefault(i,{})
            for m,c in u.items():
                v=ext(m,lift[r]);work+=len(v)
                if work>V.CAP:raise RuntimeError(("exact dual exterior move cap",work,j))
                for t,a in v.items():add(dst,t,mul(c,a))
        peak=max(peak,sum(len(r) for v in q.values() for r in v.values()))
        if peak>V.MEM:raise RuntimeError(("exact dual exterior retained cap",peak,j))
    # 2^21 from Eadj, 1/2^13 from the right evaluated vector.
    return [tuple(Q(c*256,d) for c in z) for z in ans],dict(work=work,peak=peak,denominator=str(d))


def gauss_div(x,z):
    u,v=map(Q,z)
    d=u*u+v*v
    assert d
    return mul(x,(u/d,-v/d))


def membership(cols,source):
    n=len(cols)
    rows=[[*(c[i] for c in cols),v] for i,v in enumerate(source)]
    ids=list(range(len(rows)))
    det=ONE
    for j in range(n):
        k=next(i for i in range(j,len(rows)) if rows[i][j]!=Z)
        rows[j],rows[k]=rows[k],rows[j]
        ids[j],ids[k]=ids[k],ids[j]
        p=rows[j][j]
        det=mul(det,p)
        rows[j]=[gauss_div(x,p) for x in rows[j]]
        for i in range(len(rows)):
            if i==j:continue
            c=rows[i][j]
            rows[i]=[W.add(t,W.neg(mul(c,u))) for t,u in zip(rows[i],rows[j])]
    sol=[r[-1] for r in rows[:n]]
    rem=[]
    for i,y in enumerate(source):
        v=Z
        for c,s in zip(cols,sol):v=W.add(v,mul(c[i],s))
        rem.append(W.add(y,W.neg(v)))
    fits=all(v==Z for v in rem)
    return dict(rank=n,augmented_rank=n+int(not fits),pivot_rows=ids[:n],det=V.S.B.stringify(det),
                exact_combination_on_pivot_rows=[V.S.B.stringify(v) for v in sol],
                all_row_residuals=[V.S.B.stringify(v) for v in rem],source_in_span=fits)


def h_exact(col):
    ans=Z
    for j,a in V.S.H_COEFF.items():
        z=mul(col[j],(0,-1) if V.S.H_PHASE[j] else ONE)
        ans=W.add(ans,W.sm(a,z))
    return ans


def main():
    p=ArgumentParser(description=__doc__);p.add_argument("work",type=Path)
    z=p.parse_args()
    t=monotonic()
    d=z.work
    source=d/"receipt.json"
    q=json.loads(source.read_text())
    assert q["first_nonzero"]["weight"]==[2]*5 and q["first_nonzero"]["id"]==[0,0]
    labels,y,cols=V.S.inputs()
    f=V.Frame()
    x=Exact(f)
    e=high(x,d/"22222","left",q["blocks"][0]["E"])
    r=high(x,d/"22222","right",q["blocks"][0]["R"])
    ps=x.packets(labels);assert len(ps)==104
    trail=[(B.ew(w),p,r) for w,p,r in q["first_nonzero"]["plan"]["selected_word_tree"]]
    rhs,right=r_read(x,r,ps,trail)
    col,left=l_read(x,e,ps,trail,rhs)
    assert [V.S.B.mod(v) for v in col]==q["first_nonzero"]["full_column"]
    (d/"exact-column.json").write_text(json.dumps([V.S.B.stringify(v) for v in col],indent=2)+"\n")
    result=membership([*cols,col],y)
    print(json.dumps(dict(schema="p05-c10-vector-22222-exact-promotion-v1",
        modular_parent_sha256=V.L.digest(source),
        exact_H=V.S.B.stringify(h_exact(col)),exact_col=[V.S.B.stringify(v) for v in col],
        exact_seven_row_membership=result,highest_supports=[len(e),len(r)],
        right=right,left=left,seconds=monotonic()-t),indent=2))


if __name__=="__main__":
    main()
