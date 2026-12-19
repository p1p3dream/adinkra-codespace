#!/usr/bin/env python3
"""C10 vector Hom inventory and bounded literal matched-copy reads."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations,combinations_with_replacement
from math import prod
from pathlib import Path
from time import monotonic
import json
import subprocess
import numpy as np

import p05_full32_metric_b8_traceless_block as B
import p05_full32_metric_b8_traceless_weyl as L
import p05_full32_metric_b8_traceless_factor as F
import p05_full32_metric_c10_seven_row_image as S

P,WW,ROOTS=B.P,B.WW,B.ROOTS
CAP=15_000_000
MEM=2_000_000
SEAL="a7c683eee09060a59e1c7e0aeec106795b1c811e185b1cd51d90e34889817dbb"


def inventory():
    W=B.W
    spin=Counter(W.SIGNS);v=Counter(B.VK)
    g3=W.subtract(W.symmetric(W.SIGNS,3),W.tensor(v,spin))
    rhs=W.tensor(W.tensor(g3,spin),v)
    ar=np.zeros((7,)*5,dtype=np.int64)
    for w,x in rhs.items():ar[tuple((i+6)//2 for i in w)]=x
    ex=W.exterior(W.SIGNS,10)
    result=[]
    rb=eb=0
    for h in combinations_with_replacement(range(5,-1,-1),5):
        n=W.mult(ar,h);m=W.mult(ex,h)
        dim=B.B.dim(h);rb+=n*dim;eb+=m*dim
        if n*m:
            hw=tuple(2*i for i in h)
            result.append(dict(highest_weight=h,left=m,right=n,dimension=dim,
                  pairs=[[i,j] for i in range(m) for j in range(n)],
                  exterior_slice=W.coefficient(ex,hw),raw_right_slice=int(np.count_nonzero([])),
                  right_quotient_slice=W.coefficient(ar,hw)))
    assert eb==64_512_240 and rb==5632*32*11
    assert sum(len(a["pairs"]) for a in result)==76 and len(result)==19
    return result


class Frame:
    def __init__(self):
        self.F,self.geo=B.get_frame()
        g=self.geo; f=self.F
        Y=g["Y"]; Yi=B.T.inverse(Y); cv=Y.T@Y%P
        assert np.all(np.count_nonzero(cv,axis=0)==1)
        vi=np.argmax(cv,axis=0)
        self.vd=[(int(i),int(cv[i,j])) for j,i in enumerate(vi)]
        self.vweights=list(map(B.ew,B.VK))
        self.polar={int(j):int(c) for j,c in enumerate(Yi@np.array([1,-1]+[0]*9)%P) if c}
        assert len(self.polar)==1 and {self.vweights[j] for j in self.polar}=={-2}
        raw=np.array([1,-1]+[0]*9)
        assert np.array_equal(sum(c*Y[:,j] for j,c in self.polar.items())%P,raw%P)
        self.vec_terms=[g["vector_root"][r] for r in ROOTS]
        for rt in (*ROOTS[1:],*(-z for z in ROOTS[1:])):
            assert all(not g["vector_root"][rt][j] for j in self.polar)
        self.spin_terms={r:B.B.mat_list(a) for r,a in f.roots.items()}
        self.poly=defaultdict(list)
        for a,b,c in combinations_with_replacement(range(32),3):
            w=WW[a]+WW[b]+WW[c]
            for v in range(32):
                self.poly[w+WW[v]].append((a,b,c,v))
        self.trace_support=[]
        Q=f.Qgamma
        for a in range(32):
            self.trace_support.append([[(mu,int(Q[mu,a,b])) for mu in np.flatnonzero(Q[:,a,b])]
                                       for b in range(32)])

    def basis(self,w):
        return [(*k,j) for j,v in enumerate(self.vweights) for k in self.poly[w-v]]

    @lru_cache(12000)
    def act(self,k,rt):
        f,w=k[:4],k[4]
        z={(*a,w):b for a,b in B.B.sym_act(f,self.spin_terms[rt]).items()}
        for s,v in self.geo["vector_root"][rt][w]:B.push(z,(*f,s),v)
        return z

    def trace(self,k):
        f,w=k[:4],k[4]
        z={}
        for i,j in combinations(range(3),2):
            for mu,c in self.trace_support[f[i]][f[j]]:
                B.push(z,("q",mu,f[3-i-j],f[3],w),c)
        return z

    def r_dual(self,k):
        z,c=self.F.Rdual(k[:4])
        j,d=self.vd[k[4]]
        return (*z,j),c*d%P

    def r_reverse(self,k):
        a=[self.geo["weyl_spin"][i] for i in k[:4]]
        i,c=self.geo["weyl_vector"][k[4]]
        return (*sorted(j for j,_ in a[:3]),a[-1][0],i),c*prod(d for _,d in a)%P

    def arg(self,q):
        return {(*k,j):c*d%P for k,c in q.items() for j,d in self.polar.items()}

    def contravariant_evaluation(self,q):
        out={}
        for k,c in self.arg(q).items():
            a,x=self.r_reverse(k)
            b,y=self.r_dual(a)
            B.push(out,b,c*x*y)
        return out


@lru_cache(None)
def ext_split(n):
    lhs=defaultdict(list)
    for ids in combinations(range(16),n):
        lhs[sum(WW[i] for i in ids)].append(sum(1<<i for i in ids))
    return lhs


def exterior(w,h):
    n=5-h[0]
    lo=ext_split(n)
    out=[]
    for ids in combinations(range(16,32),10-n):
        base=sum(1<<i for i in ids)
        weight=sum(WW[i] for i in ids)
        out.extend(base|m for m in lo.get(w-weight,()))
    return out


def highest(f,item,right,root):
    h=item["highest_weight"]; nh=item["right" if right else "left"]
    w=B.ew(tuple(2*i for i in h))
    ids=f.basis(w) if right else exterior(w,h)
    assert not right or len(ids)==item["raw_right_slice"]
    assert right or len(ids)==item["exterior_slice"]
    if len(ids)>13000:raise RuntimeError(("highest slice cap",h,right,len(ids),13000))
    rows=defaultdict(dict)
    for i,k in enumerate(ids):
        for j,r in enumerate(ROOTS):
            z=f.act(k,r) if right else B.B.ext_act(k,f.F.up[j])
            for a,c in z.items():rows[j,a][i]=c
        if right:
            for a,c in f.trace(k).items():rows[a][i]=c
    packet=root/("".join(map(str,h)))
    packet.mkdir(exist_ok=True)
    src=packet/("R.in" if right else "E.in");out=src.with_suffix(".out")
    with src.open("w") as t:
        t.write(f"{len(ids)} {len(rows)} {nh}\n")
        for R in rows.values():
            t.write(f"{len(R)} "+" ".join(f"{i} {c}" for i,c in R.items())+"\n")
    p=subprocess.run([str(root/"solve")],input=src.read_bytes(),capture_output=True)
    if p.returncode:raise RuntimeError(("highest solver",h,right,p.returncode,p.stderr.decode(),L.digest(src)))
    out.write_bytes(p.stdout)
    hd,mi,*raw=p.stdout.decode().splitlines()
    d,ns,rk,ins,live,work,largest,det=map(int,hd.split())
    assert d==len(ids) and ns==len(rows) and d-rk==len(raw)==nh and det
    vs=[list(map(int,v.split())) for v in raw]
    for row in rows.values():
        assert all(sum(x[i+1]*y for i,y in row.items())%P==0 for x in vs)
    vec=[{k:c for k,c in zip(ids,x[1:]) if c} for x in vs]
    cert=dict(n=d,rows=ns,rank=rk,unit=det,entries=ins,live=live,work=work,pivot_history=mi,
              pivot_free=[x[0] for x in vs],supports=list(map(len,vec)),
              input=L.digest(src),output=L.digest(out))
    return vec,cert


def packets(f,labels,inds):
    g=L.LiteralWeyl(f)
    out=[]
    q=defaultdict(dict)
    for k,c in f.F.Ra(20).items():q[sum(WW[j] for j in k)-2][k]=c
    for i in inds:
        e=defaultdict(dict)
        for m,c in f.F.Eadj(labels[i]).items():
            assert m.bit_count()==10
            e[sum(WW[j] for j in B.T.subsets(m))][m]=c
        for w in sorted(q.keys()&e.keys()):
            d,ops,tr,ti=g.transport(w)
            E=g.exterior_covector(e[w],tr)
            Qr=g.poly(q[w],tr)
            assert g.exterior_covector(E,ti)==e[w] and g.poly(Qr,ti)==q[w]
            out.append((i,w,d,Qr,E,ops))
    return out


def estimate(h,ps):
    target={x[2] for x in ps}
    weights={w:B.weight_multiplicity(h,w) for w in target}
    weights={w:d for w,d in weights.items() if d}
    todo=list(weights)
    for w in todo:
        for r in ROOTS:
            v=w+r
            if v not in weights:
                d=B.weight_multiplicity(h,v)
                if d:weights[v]=d;todo.append(v)
    return sum(weights.values()),len(weights),sum(B.weight_multiplicity(h,p[2]) for p in ps)


def paths_needed(plan,nodes):
    s=set(nodes);tree=defaultdict(list)
    for j in list(s):
        while plan.path[j][1]>=0:
            j=plan.path[j][1];s.add(j)
    for j in sorted(s):tree[plan.path[j][1]].append(j)
    return s,tree


def right_read(f,plan,rv,ps):
    by=defaultdict(dict)
    for i,p in enumerate(ps):
        if p[2] in plan.targets:by[p[2]][i]=f.contravariant_evaluation(p[3])
    nodes={j for w in by for j in plan.nodes[w]}
    s,t=paths_needed(plan,nodes)
    vals=defaultdict(dict);work=peak=0
    def visit(j,v,live):
        nonlocal work,peak
        peak=max(peak,live+len(v))
        if peak>MEM:raise RuntimeError(("right live cap",peak,j))
        w=plan.path[j][0]
        for i,a in by.get(w,{}).items():
            x=sum(c*v.get(k,0) for k,c in a.items())%P
            if x:vals[i][j]=x
        for n in t[j]:
            rt=-ROOTS[plan.path[n][2]]
            out={}
            for k,c in v.items():
                zz=f.act(k,rt);work+=len(zz)
                if work>CAP:raise RuntimeError(("right word cap",work,n))
                for a,d in zz.items():B.push(out,a,c*d)
            if out:visit(n,out,live+len(v))
    norm=sum(c*d*rv.get(a,0) for k,c in rv.items() for b,x in [f.r_reverse(k)]
              for a,y in [f.r_dual(b)] for d in [x*y%P])%P
    assert norm
    nrm=pow(norm,-1,P)
    for j in t[-1]:visit(j,rv,0)
    rhs=defaultdict(dict)
    for w,v in by.items():
        basis=plan.nodes[w]
        ids=list(v)
        a=np.array([[vals[i].get(j,0)*nrm%P for i in ids] for j in basis],dtype=np.int64)
        X=plan.solve_packets(w,a)
        for j,row in zip(basis,X):
            for i,c in zip(ids,row):
                if c:rhs[j][i]=int(c)
    return rhs,dict(work=work,peak=peak,norm=norm,needed=len(s))


def left_dual(f,plan,high,ps,rhs):
    # Accumulate at the requested descendant words, then apply the
    # transpose exterior lowering along those words back to the highest.
    s,t=paths_needed(plan,rhs)
    rows=defaultdict(dict)
    for j,V in rhs.items():
        for a,c in V.items():
            i,_,_,_,pt,_=ps[a]
            d=rows[j].setdefault(i,{})
            for m,z in pt.items():B.push(d,m,c*z)
    work=0;peak=0
    col=[0]*7
    for j in sorted(s,reverse=True):
        w,parent,r=plan.path[j]
        packet=rows.pop(j,{})
        if not packet:continue
        if parent<0:
            for i,v in packet.items():
                col[i]=(col[i]+sum(c*high.get(m,0) for m,c in v.items()))%P
            continue
        for i,a in packet.items():
            dst=rows[parent].setdefault(i,{})
            rt=B.B.mat_list(f.F.roots[-ROOTS[r]].T)
            for k,c in a.items():
                m=B.B.ext_act(k,rt);work+=len(m)
                if work>CAP:raise RuntimeError(("left dual word cap",work,j))
                for b,d in m.items():B.push(dst,b,c*d)
        peak=max(peak,sum(len(v) for s in rows.values() for v in s.values()))
        if peak>MEM:raise RuntimeError(("left dual live cap",peak,j))
    return col,dict(work=work,peak=peak,needed=len(s))


def hmod(C):
    return sum(S.B.mod((a,0))*C[i]*(pow(B.I,-1,P) if S.H_PHASE[i] else 1)
               for i,a in S.H_COEFF.items())%P


def main():
    a=ArgumentParser(description=__doc__);a.add_argument("work",type=Path)
    z=a.parse_args();z.work.mkdir(exist_ok=False)
    start=monotonic()
    labels,y,prior=S.inputs()
    s=S.B.S.D.R.DIR/"p05_full32_metric_c10_seven_row_image-20261203.json"
    assert L.digest(s)==SEAL
    f=Frame()
    ps=packets(f,labels,S.H_COEFF)
    allps=packets(f,labels,range(7))
    assert hmod([S.B.mod(v) for v in y])==S.B.mod((Q(18538,64491),0))
    inv=inventory()
    for r in inv:
        hw=r["highest_weight"]
        r["raw_right_slice"]=len(f.basis(B.ew(tuple(2*i for i in hw))))
        n,m,k=estimate(hw,ps)
        r["plan_preflight"]=[n,m,k]
        r["planning_cost"]=r["exterior_slice"]*n
    inv.sort(key=lambda r:(not r["plan_preflight"][0],r["exterior_slice"]>13000,r["planning_cost"],r["highest_weight"]))
    result=dict(schema="p05-c10-vector-pairs-v1",prior=SEAL,inventory=inv,prime=P,
                planning="ext highest slice times dependency nodes, zero support and over-cap slices last",
                H_packets=len(ps),seven_row_packets=len(allps),blocks=[],covered=[],first_nonzero=None)
    rec=z.work/"receipt.json"
    def save():rec.write_text(json.dumps(result,indent=2)+"\n")
    save()
    subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
        "p05_full32_metric_top_chart.cpp")),"-o",str(z.work/"solve")],check=True)
    for item in inv:
        h=item["highest_weight"]
        data=dict(weight=h,pairs=[])
        result["blocks"].append(data)
        if not item["plan_preflight"][0]:
            data["weight_support_zero"]=True
            result["covered"].extend([(*h,*p,"weight-zero") for p in item["pairs"]])
            save();continue
        try:
            E,ep=highest(f,item,False,z.work)
            R,rp=highest(f,item,True,z.work)
            data["E"],data["R"]=ep,rp
            plan=F.FactoredPlan(f,h,{v[2] for v in ps})
            for j,r in enumerate(R):
                rhs,rr=right_read(f,plan,r,ps)
                for i,e in enumerate(E):
                    c,ll=left_dual(f,plan,e,ps,rhs)
                    u=hmod(c)
                    data["pairs"].append(dict(id=[i,j],H=u,H_support_column=c,right=rr,left=ll))
                    result["covered"].append((*h,i,j,"residue"))
                    if u:
                        full=F.FactoredPlan(f,h,{v[2] for v in allps})
                        rhs,fr=right_read(f,full,r,allps)
                        new,fl=left_dual(f,full,e,allps,rhs)
                        assert hmod(new)==u
                        result["first_nonzero"]=dict(weight=h,id=[i,j],H=u,full_column=new,
                         right=fr,left=fl,plan=full.stats())
                        break
                if result["first_nonzero"]:break
            data["plan"]=plan.stats()
        except (RuntimeError,subprocess.CalledProcessError) as e:
            data["blocker"]=str(e)
            result["first_measured_blocker"]=str(e)
            break
        finally:save()
        if result["first_nonzero"]:break
    result["elapsed"]=monotonic()-start
    save()
    print(json.dumps({k:v for k,v in result.items() if k not in ("blocks","inventory")},indent=2))


if __name__=="__main__":
    main()
