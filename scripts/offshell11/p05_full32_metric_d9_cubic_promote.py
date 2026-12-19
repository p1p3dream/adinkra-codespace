#!/usr/bin/env python3
"""Exact D9 cubic-copy promotion on the two frozen theta-present blocks."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,product
from math import factorial,lcm,prod
from pathlib import Path
from time import monotonic
import json
import subprocess
import numpy as np

import p05_full32_metric_d9_cubic_image as M
import p05_full32_metric_c10_vector_dual_promote as E

T,J,X,V,B,S,W,P=M.T,M.J,M.X,M.V,M.B,M.S,M.W,M.P
D=T.D;Z=(0,0)


def integer(z):return X.integer(z)
def add(q,k,v):X.add(q,k,v)
def split(k):return k[:3],k[3:]
def dot(q,v):return X.dot(q,v)
def mul(a,b):return X.mul(a,b)


def sym(k,L):
    out={}
    for j,a in enumerate(k):
        for i,s in L[a]:add(out,tuple(sorted((*k[:j],i,*k[j+1:]))),s)
    return out


class Frame:
    def __init__(self,f):
        self.f=f
        self.x=X.Exact(f.base)
        self.E=self.x.E;self.M=self.x.M;self.R=self.x.R
        vv=X.units([0,1,-1,1j,-1j],1)
        Y0=f.geo["Y"]
        Y=np.array([complex(*vv[int(a)]) for a in Y0.ravel()]).reshape(11,11)
        H=Y.T@Y
        assert np.all(np.count_nonzero(H,axis=0)==1)
        Hi=np.zeros_like(H)
        for j in range(11):
            i=int(np.flatnonzero(H[:,j])[0])
            Hi[j,i]=1/H[i,j]
        Yi=Hi@Y.T
        assert np.array_equal(Yi@Y,np.eye(11))
        X.small(Yi,B.T.inverse(Y0),2)
        k=Yi@np.array([1,-1]+[0]*9)
        el=Yi@np.array([-1,-1]+[0]*9)
        eta=np.diag([-1]+[1]*10)
        M=Yi@eta@Yi.T
        self.pol={}
        for i,j,r in product(range(11),repeat=3):
            z=integer(8*(13*k[i]*k[j]*el[r]-4*k[i]*M[j,r]))
            add(self.pol,tuple(sorted((i,j,r))),z)
        assert {k:X.red(v,8) for k,v in self.pol.items()}==f.pol
        self.pd=8
        self.g=Y.T@eta@Y
        X.small(self.g,f.geo["gv"])
        self.arg={}
        a=[(j,integer(q*8)) for j,q in enumerate(self.x.ax) if q]
        for m,n,l in product(a,repeat=3):
            add(self.arg,tuple(sorted([m[0],n[0],l[0]])),mul(mul(m[1],n[1]),l[1]))
        assert {k:X.red(v,512) for k,v in self.arg.items()}==f.arg

    @lru_cache(18000)
    def r_act(self,k,r):
        a,b=split(k)
        out={(*t,*b):v for t,v in sym(a,self.E[r]).items()}
        for t,c in sym(b,self.R[r]).items():add(out,(*a,*t),c)
        return out

    @lru_cache(18000)
    def dual(self,k):
        a,b=split(k)
        u0=[self.x.revS[j] for j in a];u1=[self.x.revV[j] for j in b]
        v0=[self.x.dualS[j] for j,d in u0];v1=[self.x.dualV[j] for j,d in u1]
        dst=(*sorted(j for j,d in v0),*sorted(j for j,d in v1))
        d=prod(c for i,c in u0+u1+v0+v1)*prod(factorial(n) for n in Counter(a).values())*prod(
             factorial(n) for n in Counter(b).values())
        return dst,integer(d)

    def e_arg(self,word):
        a={1<<j:integer(8*c) for j,c in enumerate(self.x.ax) if c}
        for j in word:
            r={}
            for m,c in a.items():
                for k in np.flatnonzero(self.x.Xi[:,j]):
                    k=int(k)
                    if m&(1<<k):continue
                    v=integer(16*self.x.Xi[k,j])
                    add(r,m|(1<<k),W.sm(B.T.sign_insert(m,k),mul(c,v)))
            a=r
        r={}
        for m,c in a.items():
            n=0
            for j in B.T.subsets(m):
                i,v=self.x.norm[j]
                c=W.sm(B.T.sign_insert(n,i),mul(c,v));n|=1<<i
            add(r,n,c)
        assert {m:X.red(W.sm(2**19,c)) for m,c in r.items()}==self.f.F.Eadj(word)
        return r

    def packets(self,words):
        g=V.L.LiteralWeyl(self.f)
        unit=X.units([0,1,-1,1j,-1j],1)
        q=defaultdict(dict)
        for k,c in self.arg.items():q[M.wsum(k)-2][k]=c
        ans=[]
        for rowid,word in enumerate(words):
            e=defaultdict(dict)
            for m,c in self.e_arg(word).items():e[M.wsum(B.T.subsets(m))][m]=c
            for w in sorted(q.keys()&e.keys()):
                target,ops,Phi,Pi=g.transport(w)
                B0={}
                for m,c in e[w].items():
                    m1=0
                    for j in B.T.subsets(m):
                        k,t=Phi[j];v=unit[pow(t,-1,P)]
                        c=W.sm(B.T.sign_insert(m1,k),mul(c,v));m1|=1<<k
                    add(B0,m1,c)
                Q0={}
                for a,c in q[w].items():
                    v=[Phi[j] for j in a]
                    z=tuple(sorted(i for i,d in v))
                    for j,phase in v:c=mul(c,unit[phase])
                    for b,t in self.pol.items():
                        j,u=self.dual((*z,*b))
                        add(Q0,j,mul(c,mul(t,u)))
                ans.append((rowid,target,Q0,B0))
        return ans


def read_high(h,root,meta,j,right,f):
    w=B.ew(h)
    keys=f.basis(w) if right else M.exterior9(w,h)
    out=root/("R.out" if right else "E.out")
    assert V.L.digest(out)==meta["output"]
    fj,*r=map(int,out.read_text().splitlines()[2+j].split())
    assert fj==meta["pivot_free"][j] and r[fj]==1 and len(r)==len(keys)
    return keys,r,fj


def lift_left(x,h,root,meta,i):
    L,r,j=read_high(h,root,meta,i,False,x.f)
    val={t:E.rr(t) for t in set(r)}
    if None in val.values():
        f=Counter(c.denominator for c in val.values() if c is not None)
        d=lcm(*(u for u,n in f.items() if n>=4))
        z={k:E.center(t*d) for k,t in zip(L,r) if t}
    else:
        d=lcm(*(x.denominator for x in val.values()))
        z={k:int(val[t]*d) for k,t in zip(L,r) if t}
    assert z[L[j]]==d and d%P
    for rt in V.ROOTS:
        t=defaultdict(int)
        for m,c in z.items():
            for i,(a,b) in X.ext(m,x.E[rt]).items():
                assert not b
                t[i]+=a*c
        if any(t.values()):raise RuntimeError(("D9 exact left verification failed",h,i,d))
    return z,d


def lift_right(x,h,root,meta,j):
    L,r,fj=read_high(h,root,meta,j,True,x.f)
    A=defaultdict(dict)
    for i,k in enumerate(L):
        for j,u in enumerate(V.ROOTS):
            for m,c in x.r_act(k,u).items():add(A[j,m],i,c)
        a,b=split(k)
        for j,q in combinations(range(3),2):
            for mu,M0 in enumerate(x.x.QG):
                z=integer(M0[a[j],a[q]])
                add(A[(5,mu,a[3-j-q],*b)],i,z)
            add(A[(6,*a,b[3-j-q])],i,integer(x.g[b[j],b[q]]))
    edges=defaultdict(list)
    for row in A.values():
        if not row:continue
        i=next(iter(row));q=int(bool(row[i][1]))
        for j,z in row.items():
            assert not z[0] or not z[1]
            s=q^int(bool(z[1]))
            edges[i].append((j,s));edges[j].append((i,s))
    ph={fj:0};queue=[fj]
    for i in queue:
        for j,s in edges[i]:
            n=ph[i]^s
            if j in ph:assert ph[j]==n
            else:ph[j]=n;queue.append(j)
    v={}
    for i,c in enumerate(r):
        if not c:continue
        u=E.rr(c*pow(B.I,-ph[i],P))
        if u is None:raise RuntimeError(("D9 right rational reconstruction bound",h,i,c))
        v[i]=(Q(0),u) if ph[i] else (u,Q(0))
    assert all(T.sumz(mul(c,v.get(j,Z)) for j,c in row.items())==Z for row in A.values())
    d=lcm(*(c.denominator for z in v.values() for c in z))
    return {L[i]:tuple(int(c*d) for c in a) for i,a in v.items()},d


def native(x,ps,trail,e,ed,rr,rd,nrows,exe,path):
    den=lcm(*(c.denominator for q in rr.values() for z in q.values() for c in z))
    assert (ed*rd*den*x.pd)%P
    data=defaultdict(dict)
    for i,m in rr.items():
        for k,v in m.items():
            row,w,C,p=ps[k]
            u=data[row,i]
            for t,s in p.items():add(u,t,mul(s,tuple(int(q*den) for q in v)))
    a=next(i for i,(_,p,r) in enumerate(trail) if p==0)
    rt=-V.ROOTS[trail[a][2]]
    ec=defaultdict(int)
    for m,c in e.items():
        for b,(x0,y0) in X.ext(m,x.E[rt]).items():
            assert not y0
            ec[b]+=c*x0
    m=next(b for b in sorted(ec) if ec[b])
    with path.open("w") as f:
        f.write(f"{len(trail)} {nrows+1} {len(e)} {sum(map(len,data.values()))+1}\n")
        for u in V.ROOTS:
            for L in X.gaussian_rows(x.M[-u].T):
                assert all(not b and abs(a)==1 for j,(a,b) in L)
                f.write(str(len(L))+" "+" ".join(f"{j} {a}" for j,(a,b) in L)+"\n")
        for _,p,r in trail:f.write(f"{p} {r}\n")
        for k,c in sorted(e.items()):f.write(f"{k} {c}\n")
        f.write(f"{nrows} {a} {m} 1 0\n")
        for (i,j),r in sorted(data.items()):
            for m,c in sorted(r.items()):f.write(f"{i} {j} {m} {c[0]} {c[1]}\n")
    with path.open("rb") as f:
        v=subprocess.run([exe,"9"],stdin=f,check=True,capture_output=True)
    z=v.stdout.decode().splitlines()
    if not z[0].startswith("ok "):raise RuntimeError(z[0])
    y=[tuple(map(int,t.split())) for t in z[1:]]
    assert len(y)==nrows+1
    # Re-use the saved control key, not the last covector's mask.
    c0=next(b for b in sorted(ec) if ec[b])
    assert y[-1]==(ec[c0],0)
    q=Q(1024*rd,den*ed*x.pd)
    return [W.sm(q,a) for a in y[:-1]],dict(stats=z[0],scale=str(q),control=ec[c0],input=V.L.digest(path))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("parent",type=Path);p.add_argument("work",type=Path)
    z=p.parse_args();t=monotonic();z.work.mkdir(exist_ok=False)
    inp=z.parent/"receipt.json"
    old=json.loads(inp.read_text())
    assert old["target_hit"]
    words,y,C=M.data()
    f=M.Frame();x=Frame(f);ps=x.packets(words)
    X.solve=E.solve
    exe=z.work/"dual-exact"
    code=Path(__file__).with_name("p05_full32_metric_c10_dual_exact.cpp")
    subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include","-L/opt/homebrew/lib",
                    code,"-lgmpxx","-lgmp","-o",exe],check=True)
    res=dict(schema="p05-d9-cubic-exact-frozen-two-block-v1",parent=V.L.digest(inp),
             fit=M.FIT,gap=M.GAP,columns=[])
    def save():
        res["seconds"]=monotonic()-t
        (z.work/"receipt.json").write_text(json.dumps(res,indent=2)+"\n")
    save()
    need={tuple(q) for q in old["new_basis"]}
    for b in old["blocks"]:
        h=tuple(b["weight_doubled"]);nm="".join(map(str,h))
        ids=[q for q in b["evaluated"] if (*h,*q["id"]) in need]
        if not ids:continue
        root=z.parent/nm
        file=z.parent/(nm+"-tree.json")
        assert V.L.digest(file)==b["tree_sha256"]
        tree=json.loads(file.read_text())
        rr={}
        for q in ids:
            i,j=q["id"]
            try:
                e,ed=lift_left(x,h,root,b["highest"][0],i)
                if j not in rr:
                    r,rd=lift_right(x,h,root,b["highest"][1],j)
                    R,rp=X.r_read(x,r,ps,tree)
                    rr[j]=(R,rp,rd)
                R,rp,rd=rr[j]
                v,cert=native(x,ps,tree,e,ed,R,rd,len(words),str(exe),z.work/(nm+f"-{i}-{j}.in"))
                assert [D.mod(z) for z in v]==q["full"],((*h,i,j),v)
            except (RuntimeError,subprocess.CalledProcessError) as e:
                res["blocker"]=dict(id=(*h,i,j),error=str(e));save();return
            for a,x0 in zip(C,v,strict=True):a.append(x0)
            res["columns"].append(dict(id=(*h,i,j),full=[D.stringify(u) for u in v],
                integer_scales=[ed,rd],right=rp,left=cert))
            save()
    assert len(res["columns"])==len(need)
    res["membership"]=T.linear(C,y,old["old_pivot_rows"])
    save()
    print(json.dumps(res["membership"],indent=2))


if __name__=="__main__":
    main()
