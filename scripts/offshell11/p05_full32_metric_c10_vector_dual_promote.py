#!/usr/bin/env python3
"""Exact frozen-block promotion of the seven independent vector gains."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt,lcm
from pathlib import Path
from time import monotonic
import json
import subprocess
import numpy as np

import p05_full32_metric_c10_vector_dual_restart as N

J,X,V,B,S,P=N.J,N.X,N.V,N.B,N.S,N.P
W=X.W
Z=(0,0)


def rr(a):
    l,r=P,a%P
    p,q=0,1
    n=isqrt(P//2)
    while r>n:
        k=l//r;l,r=r,l-k*r;p,q=q,p-k*q
    return Q(r,q) if q and abs(q)<=n else None


def center(x):
    x%=P
    return x-P if x>P//2 else x


def lift_left(x,h,root,meta,j):
    word=B.ew(tuple(2*a for a in h))
    ids=V.exterior(word,h)
    m=root/"E.out";assert V.L.digest(m)==meta["output"]
    fj,*res=map(int,m.read_text().splitlines()[2+j].split())
    assert len(res)==len(ids) and fj==meta["pivot_free"][j] and res[fj]==1
    val={t:rr(t) for t in set(res)}
    if None not in val.values():
        d=lcm(*(c.denominator for c in val.values()))
        v={k:int(val[a]*d) for k,a in zip(ids,res) if a}
    else:
        den=Counter(c.denominator for c in val.values() if c is not None)
        d=1
        for a,n in den.items():
            if n>=4:d=lcm(d,a)
        v={k:center(a*d) for k,a in zip(ids,res) if a}
    assert v[ids[fj]]==d and d%P
    # A candidate obtained by rational reconstruction is not used until
    # every literal highest equation vanishes over the integers.
    for r in V.ROOTS:
        e=defaultdict(int)
        for m,c in v.items():
            for t,z in X.ext(m,x.E[r]).items():
                assert not z[1]
                e[t]+=c*z[0]
        if any(e.values()):
            raise RuntimeError(("left exact reconstruction failed",h,j,r,d,sum(bool(z) for z in e.values())))
    return v,d


def right_rows(x,ids):
    e=defaultdict(dict)
    for j,k in enumerate(ids):
        for ri,r in enumerate(V.ROOTS):
            for u,c in x.r_act(k,r).items():
                X.add(e[(ri,u)],j,c)
        for a,b in combinations(range(3),2):
            for mu,mat in enumerate(x.QG):
                c=X.integer(mat[k[a],k[b]])
                if c!=Z:X.add(e[(5,mu,k[3-a-b],k[3],k[4])],j,c)
    return [l for l in e.values() if l]


def lift_right(x,h,root,meta,j):
    word=B.ew(tuple(2*a for a in h))
    ids=x.f.basis(word)
    m=root/"R.out";assert V.L.digest(m)==meta["output"]
    fj,*res=map(int,m.read_text().splitlines()[2+j].split())
    assert len(res)==len(ids) and fj==meta["pivot_free"][j] and res[fj]==1
    rows=right_rows(x,ids)
    edges=defaultdict(list)
    for r in rows:
        i=next(iter(r))
        for j,z in r.items():
            assert not (z[0] and z[1]),(h,"mixed phase coefficient",z)
            s=int(bool(z[1]))^int(bool(r[i][1]))
            edges[i].append((j,s));edges[j].append((i,s))
    flags={fj:0}
    queue=[fj]
    for i in queue:
        for j,s in edges[i]:
            q=flags[i]^s
            if j in flags:
                if q!=flags[j]:raise RuntimeError(("right phase graph inconsistent",h,i,j))
            else:flags[j]=q;queue.append(j)
    coeff={}
    for i,a in enumerate(res):
        if a:
            if i not in flags:raise RuntimeError(("right nonzero outside normalized phase component",h,i))
            q=flags[i]
            v=rr(a*pow(B.I,-q,P))
            if v is None:raise RuntimeError(("right rational reconstruction bound",h,i,a,q))
            coeff[i]=(Q(0),v) if q else (v,Q(0))
    for r in rows:
        z=Z
        for i,a in r.items():
            if i in coeff:z=W.add(z,X.mul(a,coeff[i]))
        if z!=Z:raise RuntimeError(("right exact reconstruction failed",h,z))
    d=lcm(*(a.denominator for z in coeff.values() for a in z))
    return {ids[i]:tuple(int(a*d) for a in z) for i,z in coeff.items()},d


def solve(G,R):
    if all(not c[1] for z in G for c in z):return REAL_SOLVE(G,R)
    m=len(G)
    M=[list(g)+list(r) for g,r in zip(G,R)]
    for j in range(m):
        i=next(i for i in range(j,m) if M[i][j]!=Z)
        M[i],M[j]=M[j],M[i]
        q=M[j][j]
        M[j]=[X.gauss_div(a,q) for a in M[j]]
        for i in range(m):
            if i!=j and M[i][j]!=Z:
                v=M[i][j]
                M[i]=[W.add(c,W.neg(X.mul(v,d))) for c,d in zip(M[i],M[j])]
    out=[q[m:] for q in M]
    assert all(W.add(Z,tuple(sum(X.mul(g[k],out[k][j])[i] for k in range(m)) for i in range(2)))==b
        for g,r in zip(G,R) for j,b in enumerate(r))
    return out


REAL_SOLVE=X.solve


def native(x,ps,trail,e,ed,rr,rd,nrows,exe,native_input):
    den=lcm(*(c.denominator for row in rr.values() for v in row.values() for c in v))
    assert not (ed*den*rd)%P==0
    # Integral native exterior read, including a depth-one direct control.
    j=next(j for j,(_,p,r) in enumerate(trail) if p==0)
    r=-V.ROOTS[trail[j][2]]
    h={}
    for m,c in e.items():
        for a,b in X.ext(m,x.E[r]).items():
            assert not b[1]
            h[a]=h.get(a,0)+c*b[0]
    m=next((m for m in sorted(h) if h[m]),None);assert m is not None
    Qs=defaultdict(dict)
    for j1,R in rr.items():
        for i,v in R.items():
            w,_,_,p=ps[i]
            u=Qs[w,j1]
            for l,c in p.items():X.add(u,l,X.mul(tuple(int(a*den) for a in v),c))
    nin=sum(map(len,Qs.values()))+1
    with native_input.open("w") as f:
        f.write(f"{len(trail)} {nrows+1} {len(e)} {nin}\n")
        for rt in V.ROOTS:
            for L in X.gaussian_rows(x.M[-rt].T):
                f.write(str(len(L))+" "+" ".join(f"{i} {a}" for i,(a,b) in L if not b)+"\n")
        for w,p,r in trail:f.write(f"{p} {r}\n")
        for k,c in sorted(e.items()):f.write(f"{k} {c}\n")
        f.write(f"{nrows} {j} {m} 1 0\n")
        for (i,n),vals in sorted(Qs.items()):
            for k,c in sorted(vals.items()):f.write(f"{i} {n} {k} {c[0]} {c[1]}\n")
    with native_input.open("rb") as f:
        res=subprocess.run([exe],stdin=f,capture_output=True,check=True)
    x=res.stdout.decode().splitlines()
    if not x[0].startswith("ok "):raise RuntimeError(x[0])
    v=[tuple(map(int,z.split())) for z in x[1:]]
    assert len(v)==nrows+1 and v[-1]==(h[m],0)
    coef=Q(256*rd,den*ed)
    c=[W.sm(coef,u) for u in v[:-1]]
    return c,dict(control=h[m],integer_query_count=nin,scale=str(coef),
                  stats=x[0],input_hash=V.L.digest(native_input))


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("first",type=Path)
    ap.add_argument("old",type=Path)
    ap.add_argument("restart",type=Path)
    ap.add_argument("out",type=Path)
    z=ap.parse_args();t=monotonic()
    aa=json.loads((z.old/"receipt.json").read_text())
    gg=json.loads((z.restart/"receipt.json").read_text())
    ff=json.loads((z.first/"receipt.json").read_text())
    assert V.L.digest(z.old/"receipt.json")==N.PRIOR and gg["parent"]==N.PRIOR and gg["target_hit"]
    words,Y,C,piv,Qr,Yq,oldmap=J.data()
    # Note X.r_read resolves the solve function in its own module.
    X.solve=solve
    f=V.Frame();x=X.Exact(f);ps=x.packets(words)
    z.out.mkdir(exist_ok=False)
    exe=z.out/"dual-exact"
    code=Path(__file__).with_name("p05_full32_metric_c10_dual_exact.cpp")
    subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include",
                    "-L/opt/homebrew/lib",str(code),"-lgmpxx","-lgmp","-o",str(exe)],check=True)
    receipt=z.out/"receipt.json";out=dict(schema="p05-c10-frozen-block-exact-dual-v1",
         parent=N.PRIOR,restart=V.L.digest(z.restart/"receipt.json"),columns=[],words=words,
         original_seven_map=oldmap)
    def save():
        out["seconds"]=monotonic()-t
        receipt.write_text(json.dumps(out,indent=2)+"\n")
    save()
    ids=[tuple(u) for u in [*aa["quotient_basis"],*gg["new_basis"]]]
    groups={}
    for d,q in ((z.old,aa),(z.restart,gg)):
        for b in q["blocks"]:
            h=tuple(b["weight"]);root=d/"".join(map(str,h))
            for c in b["evaluated"]:
                if "full" in c:groups[(*h,*c["id"])]=(d,b,c,root)
    columns=[list(v) for v in zip(*C)]
    rcache={}
    for key in ids:
        h,i,j=tuple(key[:5]),key[5],key[6]
        d,b,c,root=groups[key]
        if h==(2,)*5:
            meta=[ff["blocks"][0][k] for k in ("E","R")]
            root=z.first/"22222"
        elif h==(2,2,2,2,0):
            meta=aa["blocks"][-1]["highest"]
            root=z.old/"22220"
        else:meta=b["highest"]
        try:
            e,ed=lift_left(x,h,root,meta[0],i)
            if d==z.restart:
                g=json.loads((d/("".join(map(str,h))+f"-right-{j}.json")).read_text())
                trail=g["selected_tree"]
            else:
                trail=[(B.ew(w),p,r) for w,p,r in b["plan"]["selected_word_tree"]]
            if (*h,j) not in rcache:
                r,rd=lift_right(x,h,root,meta[1],j)
                rhs,right=X.r_read(x,r,ps,trail)
                rcache[(*h,j)]=(rd,rhs,right)
            rd,rhs,right=rcache[(*h,j)]
            dst=z.out/("".join(map(str,h))+f"-exact-{i}-{j}.in")
            vec,rr=native(x,ps,trail,e,ed,rhs,rd,len(words),exe,dst)
            assert [S.B.mod(v) for v in vec]==c["full"],(key,vec)
            columns.append(vec)
            out["columns"].append(dict(id=key,full=[S.B.stringify(v) for v in vec],
                 left=rr,right=right,highest_integer_scales=[ed,rd]))
            save()
            print("promoted",key,flush=True,file=__import__("sys").stderr)
        except (RuntimeError,subprocess.CalledProcessError) as e:
            out["blocker"]=dict(id=key,error=str(e))
            save();return
    out["membership"]=X.membership(columns,Y)
    save()
    print(json.dumps(out["membership"],indent=2))


if __name__=="__main__":
    main()
