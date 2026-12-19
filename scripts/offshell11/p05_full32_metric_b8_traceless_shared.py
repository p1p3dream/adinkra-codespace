#!/usr/bin/env python3
"""Share literal exterior tape across independently solved highest-copy RHSs."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from time import monotonic
import json
import subprocess

import p05_full32_metric_b8_traceless_weyl as W
from p05_full32_metric_b8_scalar_seal import digest
from p05_full32_metric_b8_traceless_shapovalov import read_highs
from p05_full32_metric_b8_traceless_slices import archived_proof
from p05_full32_metric_b8_traceless_factor import FactoredPlan,factored_read_right

B,T,P=W.B,W.T,W.P
CAP=W.CAP


def union_words(plan,targets):
    need=set(targets)
    for j in list(need):
        while plan.path[j][1]>=0:
            j=plan.path[j][1]
            need.add(j)
    return need


def shared_left(F,plan,ev,packets,rhss,limit):
    by=defaultdict(lambda:defaultdict(list))
    for k,r in rhss.items():
        for j,pairs in r.items():
            for i,c in pairs.items():by[j][i].append((k,c))
    need=union_words(plan,by)
    child=defaultdict(list)
    for j in sorted(need):child[plan.path[j][1]].append(j)
    cols={k:[0]*42 for k in rhss}
    work=peak=reads=read_terms=coefficient_terms=audit_terms=0
    withheld=(1,7,14,41)
    direct={k:{i:0 for i in withheld} for k in rhss}
    def visit(j,v,live):
        nonlocal work,peak,reads,read_terms,coefficient_terms,audit_terms
        live+=len(v)
        if live>W.ENTRY_CAP:raise RuntimeError(("shared E entries cap",plan.H,live,j))
        peak=max(peak,live)
        for z,targets in by.get(j,{}).items():
            i,_,_,_,q,_=packets[z]
            read=sum(c*v.get(m,0) for m,c in q.items())%P
            reads+=1;read_terms+=len(q)
            if read:
                for k,c in targets:cols[k][i]=(cols[k][i]+read*c)%P
                coefficient_terms+=len(targets)
        # Control entries use their own RHS dictionaries and the reverse
        # sum order. They do not contribute to the batched accumulators.
        for k,r in rhss.items():
            for z,a in r.get(j,{}).items():
                i,_,_,_,q,_=packets[z]
                if i in withheld:
                    raw=sum(vv*q.get(m,0) for m,vv in v.items())
                    direct[k][i]=(direct[k][i]+a*raw)%P
                    audit_terms+=len(v)
        for n in child[j]:
            g=F.F.down[plan.path[n][2]]
            a={}
            for m,c in v.items():
                z=B.B.ext_act(m,g)
                work+=len(z)
                if work>limit:raise RuntimeError(("shared E literal work cap",plan.H,work,n))
                for l,d in z.items():B.push(a,l,c*d)
            assert a
            visit(n,a,live)
    for j in child[-1]:visit(j,ev,0)
    assert all(cols[k][i]==direct[k][i] for k in cols for i in withheld)
    return cols,dict(withheld_rows=withheld,withheld_direct=direct,withheld_dot_terms=audit_terms,moves=work,peak=peak,paths=len(need),independent_tape_paths=sum(
        len(union_words(plan,r)) for r in rhss.values()),distinct_packet_reads=reads,
        packet_dot_terms=read_terms,copy_coefficient_terms=coefficient_terms)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workdir",type=Path,required=True)
    p.add_argument("--archives",type=Path,nargs="+",required=True)
    p.add_argument("--prefix",type=Path,required=True)
    p.add_argument("--weights",nargs="+",required=True)
    p.add_argument("--preflight-only",action="store_true")
    x=p.parse_args()
    root=x.workdir;root.mkdir(exist_ok=False)
    d=B.D.R.DIR
    files=[d/f"p05_full32_metric_b8_traceless_{a}-20261203.json" for a in ("block","shapovalov","slices")]
    files += [d/"p05_full32_metric_b8_scalar_block-20261203.json",d/"p05_full32_metric_top_chart-20261203.json"]
    base,cont,slices,scalar,chart=[json.loads(f.read_bytes()) for f in files]
    prefix=json.loads(x.prefix.read_bytes())
    assert prefix["inputs"]=={f.name:digest(f) for f in files}
    I={''.join(map(str,a["highest_weight"])):a for a in base["inventory"]}
    columns={}
    def record(w,i,j,c):
        a=columns.setdefault(w,{})
        assert (i,j) not in a
        a[i,j]=c
    for b in base["blocks"]:
        for c,z in zip(b["columns"],b["proof"]["normalized_projection_pairings"],strict=True):
            record(b["weight"],z["left"],z["right"],c)
    for z in cont["new_columns"]:record(cont["weight"],z["left"],z["right"],z["column"])
    for b in slices["blocks"]:
        for z in b["new_columns"]:record(b["weight"],z["left"],z["right"],z["column"])
    for b in prefix["blocks"]:
        for z in b["columns"]:record(b["weight"],z["left"],z["right"],z["column"])
    out=dict(schema="p05-shared-exterior-factored-gram-v1",inputs=prefix["inputs"],
             prefix_sha256=digest(x.prefix),blocks=prefix["blocks"][:],shared=[])
    start=monotonic()
    F=B.Frame();W.checks_invariance(F)
    packets,_=W.LiteralWeyl(F).packets(chart["chart_rows"],range(42))
    tgt={r[2] for r in packets}
    assert sum(map(len,columns.values()))==prefix["total_columns"]
    def seal():
        cols=[c for v in columns.values() for c in v.values()]
        out.update(ranks=B.rollup(cols,scalar),total_columns=len(cols),elapsed=monotonic()-start)
        dest=root/"progress.json";tmp=root/"progress.tmp"
        tmp.write_text(json.dumps(out,indent=2)+"\n");tmp.replace(dest)
    for w in x.weights:
        m=I[w];h=tuple(m["highest_weight"])
        done={u for u in columns.get(w,{})}
        expected={(i,j) for i in range(m["left_multiplicity"]) for j in range(m["right_multiplicity"])}
        missing=sorted(expected-done);assert missing
        previous=[z for z in prefix["blocks"] if z["weight"]==w]
        mr=sum(z.get("right_moves",0) for z in previous)
        ml=sum(z.get("left_moves",0) for z in previous)
        b=dict(weight=w,previous_right_moves=mr,previous_left_moves=ml,columns=[],missing=missing)
        out["shared"].append(b);out["blocks"].append(b)
        t=monotonic()
        try:
            plan=FactoredPlan(F,h,tgt)
            b["plan"]=plan.stats()
            dst=next((a/w for a in x.archives if (a/w).is_dir()),None)
            if dst is None:
                exe=root/"solve"
                if not exe.exists():
                    subprocess.run(["clang++","-O3","-std=c++17",str(Path(B.__file__).with_name(
                        "p05_full32_metric_top_chart.cpp")),"-o",str(exe)],check=True)
                dst=root/w;dst.mkdir()
                E,e=B.highest(F,h,m["left_multiplicity"],False,dst)
                R,r=B.highest(F,h,m["right_multiplicity"],True,dst)
                hp={"E":e,"R":r}
            else:
                hp=archived_proof(dst,F,h,m)
                E,R=read_highs(dst,h,F,hp)
            R,norm=B.orthogonal_highs(F,R)
            b["highest"]=hp;b["normalization"]=norm
            for old in previous:
                if "normalization" in old:assert norm==old["normalization"]
            allrhs={};b["right"]=[]
            for j in sorted({j for i,j in missing}):
                rhs,rproof=factored_read_right(F,plan,R[j],packets,CAP-mr)
                mr+=rproof["moves"]
                b["right"].append(dict(right=j,work=rproof))
                allrhs[j]=rhs
            wsets={}
            b["shared_plan"]=[]
            for i in sorted({i for i,j in missing}):
                need={j:a for j,a in allrhs.items() if (i,j) in missing}
                wsets[i]=need
                b["shared_plan"].append(dict(left=i,union_paths=len(union_words(plan,{k for u in need.values() for k in u})),
                    separate_paths=sum(len(union_words(plan,u)) for u in need.values()),
                    total_rhs_terms=sum(sum(map(len,z.values())) for z in need.values())))
            b["plan"]=plan.stats()
            if not x.preflight_only:
                for i,need in wsets.items():
                    v,lproof=shared_left(F,plan,E[i],packets,need,CAP-ml)
                    ml+=lproof["moves"]
                    for j,c in sorted(v.items()):
                        record(w,i,j,c)
                        b["columns"].append(dict(left=i,right=j,column=c,left_work=lproof))
                    seal()
                    if out["ranks"]["joint_with_controls"]["rank"]==42:break
        except RuntimeError as exc:
            if "cap" not in str(exc):raise
            b["capped"]=str(exc)
        b.update(right_moves=mr-b["previous_right_moves"],left_moves=ml-b["previous_left_moves"],
                 seconds=monotonic()-t,complete=set(columns.get(w,{}))==expected)
        seal()
        print(w,"added",len(b["columns"]),"R/E",mr,ml,b.get("shared_plan"),b.get("capped"),
            [out["ranks"][k]["rank"] for k in ("joint","joint_with_controls","joint_with_controls_and_r")],flush=True)
        if out["ranks"]["joint_with_controls"]["rank"]==42:break
    seal()


if __name__=="__main__":
    main()
