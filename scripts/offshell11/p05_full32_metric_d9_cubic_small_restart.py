#!/usr/bin/env python3
"""Exact unary/signed-binary reduction of the one capped cubic exterior chart."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
from time import monotonic
import json
import subprocess

import p05_full32_metric_d9_cubic_complete as C
import p05_full32_metric_d9_cubic_promote as E
import p05_full32_metric_c10_vector_dual_restart as N

M,J,X,V,T,S,B,W,P=C.M,C.J,C.X,C.V,C.T,C.S,C.B,C.W,C.P
D=T.D
Z=(0,0)
H=(3,3,1,1,1)
NM="33111"


class SignedDSU:
    def __init__(self,n):
        self.parent=list(range(n))
        self.size=[1]*n
        self.sign=[1]*n
        self.kill=[False]*n
    def find(self,i):
        j=self.parent[i]
        if j==i:return i,1
        r,s=self.find(j)
        self.parent[i]=r
        self.sign[i]*=s
        return r,self.sign[i]
    def zero(self,i):
        j,_=self.find(i)
        c=not self.kill[j]
        self.kill[j]=True
        return c
    def join(self,i,j,s):
        a,u=self.find(i);b,v=self.find(j)
        d=s*u*v
        if a==b:return self.zero(a) if d<0 else False
        if self.size[a]<self.size[b]:a,b=b,a
        self.parent[b]=a
        self.sign[b]=d
        self.size[a]+=self.size[b]
        self.kill[a]=self.kill[a] or self.kill[b]
        return True
    def reduce(self,row):
        t={}
        for i,c in row.items():
            j,s=self.find(i)
            if self.kill[j]:continue
            v=t.get(j,0)+c*s
            if v:t[j]=v
            elif j in t:del t[j]
        return t


def left(f,x,work,replay=None):
    L=M.exterior9(B.ew(H),H)
    assert len(L)==16093
    eq=defaultdict(dict)
    for j,k in enumerate(L):
        for n,u in enumerate(V.ROOTS):
            for a,c in X.ext(k,x.E[u]).items():
                assert c[1]==0 and c[0] in (-1,1)
                eq[n,a][j]=c[0]
    R=list(eq.values());dv=SignedDSU(len(L))
    rounds=[]
    for k in range(30):
        ch=un=bi=0
        for row in R:
            r=dv.reduce(row)
            if len(r)==1:
                i=next(iter(r));q=dv.zero(i);un+=q;ch+=q
            elif len(r)==2:
                (a,x0),(b,y)=r.items()
                if abs(x0)==abs(y):
                    q=dv.join(a,b,-x0//y);bi+=q;ch+=q
        rn={dv.find(i)[0] for i in range(len(L)) if not dv.kill[dv.find(i)[0]]}
        rounds.append((len(rn),un,bi))
        if not ch:break
    q=sorted(rn);rev={v:i for i,v in enumerate(q)}
    red=[dv.reduce(row) for row in R];red=[row for row in red if row]
    cert=dict(original_columns=len(L),original_rows=len(R),rounds=rounds,
              reduced_columns=len(q),reduced_rows=len(red),cap=13000)
    p=work/"compressed.json"
    p.write_text(json.dumps(cert,indent=2)+"\n")
    if len(q)>13000:raise RuntimeError(("compressed highest slice cap",len(q),13000))
    src=work/"E-compressed.in"
    with src.open("w") as f0:
        f0.write(f"{len(q)} {len(red)} 1\n")
        for l in red:
            nz=sorted((rev[j],c%P) for j,c in l.items() if c%P)
            assert nz
            f0.write(str(len(nz))+" "+" ".join(f"{j} {c}" for j,c in nz)+"\n")
    out=src.with_suffix(".out")
    if replay:
        assert V.L.digest(src)==replay["input"] and V.L.digest(out)==replay["output"]
        raw=out.read_bytes()
    else:
        b=subprocess.run([str(work/"solve")],input=src.read_bytes(),capture_output=True)
        if b.returncode:raise RuntimeError(("compressed solver cap",b.stderr.decode()))
        raw=b.stdout
        out.write_bytes(raw)
    a,p,*vec=raw.decode().splitlines()
    d,nr,rk,I,live,ops,mx,unit=map(int,a.split())
    assert d==len(q) and nr==len(red) and d-rk==len(vec)==1 and unit
    free,*vars=map(int,vec[0].split())
    assert vars[free]==1
    import p05_full32_metric_c10_vector_dual_promote as R0
    val={t:R0.rr(t) for t in set(vars)}
    if any(c is None for c in val.values()):raise RuntimeError("compressed highest rational reconstruction")
    from math import lcm
    den=lcm(*(a.denominator for a in val.values()))
    raw=[]
    for i in range(len(L)):
        j,s=dv.find(i)
        raw.append(0 if dv.kill[j] else s*int(val[vars[rev[j]]]*den))
    assert all(not sum(c*raw[j] for j,c in row.items()) for row in R)
    e={m:a for m,a in zip(L,raw) if a}
    cert.update(free_coordinate=q[free],unit=unit,rk=rk,input=V.L.digest(src),output=V.L.digest(out),
                highest_support=len(e),compressed_elimination_work=ops,exact_highest_scale=den)
    return e,den,cert


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("work",type=Path)
    z=ap.parse_args();t=monotonic();z.work.mkdir(exist_ok=False)
    out=dict(schema="p05-d9-cubic-33111-unary-binary-restart-v1",fit=C.FIT,miss=C.MISS)
    file=z.work/"receipt.json"
    def save():C.save(file,out,t)
    save()
    here=Path(__file__)
    for n,e,extra in (("p05_full32_metric_top_chart.cpp","solve",[]),
        ("p05_full32_metric_c10_dual_exact.cpp","dual-exact",["-I/opt/homebrew/include","-L/opt/homebrew/lib","-lgmpxx","-lgmp"])):
        subprocess.run(["clang++","-O3","-std=c++17",here.with_name(n),*extra,"-o",z.work/e],check=True)
    w,Y,O,piv,Qr,fit,miss=C.data()
    f=M.Frame();x=E.Frame(f)
    try:
        e,ed,c=left(f,x,z.work)
        out["left_highest"]=c;save()
        q=dict(highest_doubled=H,left=1,right=1,exterior_slice=16093)
        R,rc=M.highest(f,q,True,z.work)
        r,rd=E.lift_right(x,H,z.work/NM,rc,0)
        out["right_highest"]=rc;save()
        ps=x.packets(w)
        M.patch_weights()
        plan=V.F.FactoredPlan(f,tuple(Q(j,2) for j in H),{a[1] for a in ps})
        X.solve=E.E.solve
        rhs,rp=X.r_read(x,r,ps,plan.path)
        v,lc=E.native(x,ps,plan.path,e,ed,rhs,rd,len(w),str(z.work/"dual-exact"),z.work/"33111-exact.in")
        out.update(full=[D.stringify(a) for a in v],right=rp,left=lc)
    except (RuntimeError,subprocess.CalledProcessError,AssertionError) as e:
        out["blocker"]=str(e)
    save()
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
