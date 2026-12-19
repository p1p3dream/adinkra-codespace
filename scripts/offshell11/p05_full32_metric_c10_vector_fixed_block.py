#!/usr/bin/env python3
"""Continue the genuine vector-copy inventory on the frozen sextuple block."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as Q
from pathlib import Path
from time import monotonic
import json
import subprocess
import numpy as np

import p05_full32_metric_c10_vector_exact as X
import p05_full32_metric_theta_nine_sextuple as K

V,B,S=X.V,X.B,X.V.S
P,W=V.P,X.W
SLICE="64c8f1c2ffc329ef4bcf52690a9420a683655ca80f5fb51a2bf37d6e53f165b1"
MAX_WORD=15_000_000
MAX_LIVE=2_000_000
ZERO=(0,0)


def data():
    base=K.SRC.S.D.R.DIR
    old=base/"p05_full32_metric_c10_vector_exact-20261203.json"
    f=base/"p05_full32_metric_theta_nine_sextuple-20261203.json"
    assert V.L.digest(old)==K.SEAL and V.L.digest(f)==SLICE
    j=json.loads(f.read_text());x=json.loads(old.read_text())
    oldwords,y,cols=S.inputs()
    new=[S.D.gaussian(z) for z in x["exact_col"]]
    cols.append(new)
    words=[]; Y=[];C=[]
    records={tuple(v["word"]):v for v in j["records"]}
    for o in j["orbits"]:
        if o["zero"]:continue
        w=tuple(o["rep"]);r=records[w]
        words.append(w);Y.append(S.D.gaussian(r["source"]));C.append(list(map(S.D.gaussian,r["columns"])))
    assert len(words)==18
    rel={}
    for o in j["orbits"]:
        if o["zero"]:continue
        i=words.index(tuple(o["rep"]))
        for w,t in o["members"]:rel[tuple(w)]=(i,t)
    oldmap=[]
    for i,w in enumerate(oldwords):
        if w in rel:
            j1,t=rel[w]
            assert W.sm(t,Y[j1])==y[i] and [W.sm(t,c) for c in C[j1]]==[x[i] for x in cols]
            oldmap.append([j1,t])
        else:
            oldmap.append([len(words),1])
            words.append(w);Y.append(y[i]);C.append([x[i] for x in cols])
    prior=[oldmap[i][0] for i in x["exact_seven_row_membership"]["pivot_rows"]]
    assert len(set(prior))==5 and all(oldmap[i][1]==1 for i in x["exact_seven_row_membership"]["pivot_rows"])
    # Q_i=e_i-c_i M_piv^{-1}e_piv, exact Q(i) in phase-independent rows.
    Cm=list(zip(*[C[i] for i in prior]))
    # membership takes columns: each column here is one pivot's c_i.
    piv=[C[i] for i in prior]
    Qs=[]
    Yq=[]
    for c,v in zip(C,Y):
        d=X.membership(piv,c)
        assert d["source_in_span"]
        row=[S.D.gaussian(t) for t in d["exact_combination_on_pivot_rows"]]
        Qs.append(row)
        for i,z in zip(prior,row):v=W.add(v,W.neg(X.mul(Y[i],z)))
        Yq.append(v)
    assert any(q!=ZERO for q in Yq) and all(Yq[i]==ZERO for i in prior)
    assert len(Cm)==5 and all(len(t)==5 for t in Cm)
    return words,Y,C,prior,Qs,Yq,oldmap


def quotient(c,Q,prior):
    p=[c[i] for i in prior]
    return [(x-sum(S.B.mod(a)*b for a,b in zip(r,p)))%P for r,x in zip(Q,c)]


def reduce2(c,b):
    R=list(map(int,c));w=0
    for i,v in b:
        k=R[i]
        if k:R=[(x-k*y)%P for x,y in zip(R,v)];w+=1
    return R,w


def admit(c,b):
    v,w=reduce2(c,b)
    j=next((i for i,x in enumerate(v) if x),None)
    if j is None:return False,None,w
    z=v[j]
    b.append((j,[x*pow(z,-1,P)%P for x in v]))
    return True,(j,z),w


def packet_compress(p):
    out=[]
    ids={}
    back=[]
    for x in p:
        token=(x[2],tuple(sorted(x[3].items())))
        if token not in ids:
            ids[token]=len(out);out.append(x)
        back.append(ids[token])
    return out,back


def right_read(f,plan,rv,ps,unique,back):
    rhs,cert=V.right_read(f,plan,rv,unique)
    rowmap=defaultdict(list)
    for i,j in enumerate(back):rowmap[j].append(i)
    expanded=defaultdict(dict)
    for n,row in rhs.items():
        for a,c in row.items():
            for j in rowmap[a]:expanded[n][j]=c
    return expanded,cert


def shared_left(f,plan,e,packets,rhslist,nrows):
    nodes={k for r in rhslist for k in r}
    need,tree=V.paths_needed(plan,nodes)
    n=0;peak=0
    out=[[0]*nrows for d in rhslist]
    data=defaultdict(set)
    for r in rhslist:
        for j,v in r.items():data[j].update(v)
    def dfs(j,v,live):
        nonlocal n,peak
        peak=max(peak,live+len(v))
        if peak>MAX_LIVE:raise RuntimeError(("shared left retained cap",peak,j))
        scratch={k:sum(d*v.get(m,0) for m,d in packets[k][4].items())%P for k in data[j]}
        for b,rr in zip(out,rhslist):
            for i,a in rr.get(j,{}).items():
                k=packets[i][0]
                b[k]=(b[k]+a*scratch[i])%P
        for k in tree[j]:
            z={}
            rt=f.F.down[plan.path[k][2]]
            for m,a in v.items():
                T=B.B.ext_act(m,rt);n+=len(T)
                if n>MAX_WORD:raise RuntimeError(("shared left move cap",n,k))
                for j0,x in T.items():B.push(z,j0,a*x)
            dfs(k,z,live+len(v))
    dfs(0,e,0)
    return out,dict(moves=n,peak=peak,nodes=len(need))


# Exact lift helper for the 22222 second right copy. Supports both
# saved highest free-coordinate normalizations without reselection.
def high_exact_22222(x,root,right,i,cert):
    f=root/("R.out" if right else "E.out")
    assert V.L.digest(f)==cert["output"]
    h=(2,)*5;w=B.ew((4,)*5)
    ids=x.f.basis(w) if right else V.exterior(w,h)
    small=X.units([0,1,-1,1j,-1j,2,-2,2j,-2j],1)
    row=list(map(int,f.read_text().splitlines()[2+i].split()))
    assert len(row)==len(ids)+1 and row[0]==cert["pivot_free"][i]
    z={k:small[c] for k,c in zip(ids,row[1:]) if c}
    assert z[ids[row[0]]]==X.ONE
    for r in V.ROOTS:
        u={}
        for k,a in z.items():
            for b,c in (x.r_act(k,r) if right else X.ext(k,x.E[r])).items():
                X.add(u,b,X.mul(a,c))
        assert not u
    if right:
        u={}
        for k,c in z.items():
            for a,b in __import__("itertools").combinations(range(3),2):
                for mu,mat in enumerate(x.QG):
                    X.add(u,(mu,k[3-a-b],k[3],k[4]),X.mul(c,X.integer(mat[k[a],k[b]])))
        assert not u
    return z


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument("archive",type=Path)
    a.add_argument("work",type=Path)
    z=a.parse_args()
    z.work.mkdir(exist_ok=False)
    start=monotonic()
    arc=z.archive/"receipt.json"
    assert V.L.digest(arc)==K.MOD
    old=json.loads(arc.read_text())
    words,Y,oldC,piv,Qr,Yq,oldmap=data()
    r=[S.B.mod(v) for v in Yq]
    f=V.Frame();ps=V.packets(f,words,range(len(words)))
    pp,back=packet_compress(ps)
    inv=old["inventory"]
    for item in inv:
        est=V.estimate(tuple(item["highest_weight"]),ps)
        item["fixed_preflight"]=est
        item["cost"]=est[0]*item["exterior_slice"]
    inv.sort(key=lambda t:(t["highest_weight"]!=[2]*5,
                            t["exterior_slice"]>13000,t["cost"]))
    out=dict(schema="p05-c10-vector-frozen-slice-continuation-v1",slice_hash=SLICE,
             old_inventory=K.MOD,words=words,prior_pivots=piv,final_seven_reconstruction=oldmap,
             exact_quotient=[[S.B.stringify(v) for v in row] for row in Qr],
             exact_source_residual=[S.B.stringify(v) for v in Yq],
             packet_count=len(ps),distinct_right_packets=len(pp),inventory=inv,blocks=[],
             quotient_basis=[],old_target_in_span=False,modular_target_hit=False)
    receipt=z.work/"receipt.json"
    def save():
        out["seconds"]=monotonic()-start
        t=receipt.with_suffix(".part")
        t.write_text(json.dumps(out,indent=2)+"\n")
        t.replace(receipt)
    save()
    subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
      "p05_full32_metric_top_chart.cpp")),"-o",str(z.work/"solve")],check=True)
    basis=[]
    for a in inv:
        h=tuple(a["highest_weight"])
        block=dict(weight=h,evaluated=[])
        out["blocks"].append(block)
        save()
        try:
            if h==(2,)*5:
                frame=X.Exact(f)
                d=old["blocks"][0]
                ev=high_exact_22222(frame,z.archive/"22222",False,0,d["E"])
                rv=high_exact_22222(frame,z.archive/"22222",True,1,d["R"])
                e=[{k:X.red(c) for k,c in ev.items()}]
                rs=[(1,{k:X.red(c) for k,c in rv.items()})]
                block["source"]=K.MOD
            else:
                e,ep=V.highest(f,a,False,z.work)
                R,rp=V.highest(f,a,True,z.work)
                rs=list(enumerate(R))
                block["highest"]=[ep,rp]
            plan=V.F.FactoredPlan(f,h,{p[2] for p in pp})
            rlist=[];rstats=[]
            for j,v in rs:
                rr,c=right_read(f,plan,v,ps,pp,back)
                rlist.append(rr);rstats.append(c)
            block["right"]=rstats
            for i,v in enumerate(e):
                cc,stats=shared_left(f,plan,v,ps,rlist,len(words))
                for ((j,_),c) in zip(rs,cc):
                    col=quotient(c,Qr,piv)
                    ok,p0,_=admit(col,basis)
                    desc=dict(id=[i,j],full=c,quotient=col,pivot=p0,left=stats)
                    block["evaluated"].append(desc)
                    if ok:out["quotient_basis"].append([*h,i,j])
                    out["modular_target_hit"]=not any(reduce2(r,basis)[0])
                    save()
                    if out["modular_target_hit"]:break
                if out["modular_target_hit"]:break
            block["plan"]=plan.stats()
        except (RuntimeError,subprocess.CalledProcessError) as err:
            block["blocker"]=str(err)
            out["first_cap"]=str(err)
            break
        finally:save()
        if out["modular_target_hit"]:break
    save()
    print(json.dumps(dict(covered=[(d["weight"],[x["id"] for x in d["evaluated"]]) for d in out["blocks"]],
         quotient_basis=out["quotient_basis"],modular_target_hit=out["modular_target_hit"],
         first_cap=out.get("first_cap"),seconds=out["seconds"]),indent=2))


if __name__=="__main__":
    main()
