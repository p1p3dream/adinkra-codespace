#!/usr/bin/env python3
"""Exact common-fit promotion and source-independent cubic rank audit."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
from time import monotonic
import json
import subprocess

import p05_full32_metric_d9_cubic_complete as C
import p05_full32_metric_d9_cubic_promote as E

M,J,X,V,B,S,W,P=C.M,C.J,C.X,C.V,C.B,C.S,C.W,C.P
T,D=C.T,C.D
Z=(0,0)
RECOVER={(5,3,3,3,1,1,0):1440,(5,3,3,1,1,2,0):1620}


def left(x,key,root,meta):
    h,i=tuple(key[:5]),key[5]
    if key not in RECOVER:
        e,d=E.lift_left(x,h,root,meta,i)
        return e,d,"coordinate rational reconstruction"
    L,row,j=E.read_high(h,root,meta,i,False,x.f)
    d=RECOVER[key]
    e={k:E.E.center(v*d) for k,v in zip(L,row,strict=True) if v}
    assert e[L[j]]==d and d%P
    from collections import defaultdict
    for rt in V.ROOTS:
        total=defaultdict(int)
        for m,c in e.items():
            for i,(a,b) in X.ext(m,x.E[rt]).items():
                assert not b
                total[i]+=a*c
        assert not any(total.values()),(key,"common-scale full raising check")
    return e,d,"centered common-scale lift, all exact raising equations verified"


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("screen",type=Path)
    ap.add_argument("prior",type=Path)
    ap.add_argument("work",type=Path)
    ap.add_argument("--retry",type=Path)
    z=ap.parse_args();t=monotonic();z.work.mkdir(exist_ok=False)
    g=z.screen/"receipt.json";a=json.loads(g.read_text())
    h=z.prior/"receipt.json";old=json.loads(h.read_text())
    assert V.L.digest(h)==C.SCREEN and a["fit"]==C.FIT and a["failed_witness"]==C.MISS
    words,Y,base,piv,Qr,fit,miss=C.data()
    assert a["disjoint_target"]==[list(w) for w in words] and len(words)==42
    present=[list(c) for c in zip(*base)]
    groups={}
    for b in a["blocks"]:
        h=tuple(b["doubled_highest"])
        for q in b["evaluated"]:
            if "full" in q:groups[(*h,*q["id"])]=(z.screen,b,q,False)
    oldblock=old["blocks"][0]
    h=tuple(oldblock["weight_doubled"])
    assert h==(3,)*5
    for q in oldblock["evaluated"]:
        groups[(*h,*q["id"])]=(z.prior,oldblock,q,True)
    priority=[tuple(k) for k in a["quotient_basis"]]
    keys=[*priority,*[k for k in groups if k not in priority]]
    assert len(keys)==17
    if z.retry:
        checkpoint=json.loads(z.retry.read_text())
        assert checkpoint["screen"]==V.L.digest(g)
        keys=[tuple(item["id"]) for item in checkpoint["blocked"]]
        assert keys and set(keys)<=set(RECOVER)
    out=dict(schema="p05-d9-cubic-frozen42-exact-v1",screen=V.L.digest(g),prior=C.SCREEN,
             fit=C.FIT,miss=C.MISS,exact_columns=[],blocked=[],old_kernel_retained=True,
             retry_parent=V.L.digest(z.retry) if z.retry else None)
    file=z.work/"receipt.json"
    def save():C.save(file,out,t)
    save()
    f=M.Frame();x=E.Frame(f);ps=x.packets(words)
    X.solve=E.E.solve
    exe=z.work/"dual-exact"
    code=Path(__file__).with_name("p05_full32_metric_c10_dual_exact.cpp")
    subprocess.run(["clang++","-O3","-std=c++17","-I/opt/homebrew/include",
        "-L/opt/homebrew/lib",code,"-lgmpxx","-lgmp","-o",exe],check=True)
    rc={}
    for key in keys:
        h,i,j=tuple(key[:5]),key[5],key[6]
        root,b,q,oldq=groups[key]
        nm="".join(map(str,h))
        try:
            e,ed,ec=left(x,key,root/nm,b["highest"][0])
            if (*h,j) not in rc:
                r,rd=E.lift_right(x,h,root/nm,b["highest"][1],j)
                file0=root/(nm+"-tree.json")
                assert V.L.digest(file0)==b["tree_sha256"]
                tree=json.loads(file0.read_text())
                wanted={w for _,w,_,_ in ps};have={w for w,p,r in tree}
                missing={w for w in wanted-have if M.weight(tuple(Q(a,2) for a in h),w)}
                if missing:
                    M.patch_weights()
                    plan=V.F.FactoredPlan(f,tuple(Q(a,2) for a in h),wanted)
                    tree=plan.path
                RHS,right=X.r_read(x,r,ps,tree)
                rc[(*h,j)]=(RHS,rd,tree,right,len(missing))
            RHS,rd,tree,right,added=rc[(*h,j)]
            v,meta=E.native(x,ps,tree,e,ed,RHS,rd,len(words),str(exe),z.work/(nm+f"-{i}-{j}.in"))
            assert [D.mod(t) for t in v[:len(q["full"])]]==q["full"],(key,q["full"],v)
            out["exact_columns"].append(dict(id=key,full=[D.stringify(t) for t in v],
                prior_partial=oldq,integer_scales=[ed,rd],right=right,left=meta,
                highest_check=ec,extended_weights=added))
        except (RuntimeError,subprocess.CalledProcessError,AssertionError,KeyError) as err:
            out["blocked"].append(dict(id=key,error=repr(err)))
            save()
            continue
        if key in priority:
            allc=[*present,*[list(map(S.D.gaussian,r["full"])) for r in out["exact_columns"] if tuple(r["id"]) in priority]]
            ok=T.linear(list(map(list,zip(*allc))),Y,piv)
            out["shared_inclusion"]=ok
            out["fit_columns"]=[r["id"] for r in out["exact_columns"] if tuple(r["id"]) in priority]
        save()
        print("promoted",key,flush=True,file=__import__("sys").stderr)
    if not z.retry:
        cubic=present[-2:]+[list(map(S.D.gaussian,r["full"])) for r in out["exact_columns"]]
        image=T.linear(list(map(list,zip(*cubic))),[Z]*len(words),piv)
        lower=image["rank"];missing=20-len(cubic)
        out["exact_cubic_coverage"]=dict(domain_received=len(cubic),unread=missing,
             projected_rank_lower=lower,projected_rank_upper=min(12,lower+missing),
             tested_image_certificate=image,calculation="unread contributes at most one rank per matched pair")
    save()
    print(json.dumps({k:out.get(k) for k in ("shared_inclusion","fit_columns","exact_cubic_coverage","blocked","seconds")},indent=2))


if __name__=="__main__":
    main()
