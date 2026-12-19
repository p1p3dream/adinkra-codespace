#!/usr/bin/env python3
"""Continue the certified traceless B8 word projection by unsealed copy IDs."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json
import subprocess
import sys

from p05_full32_metric_b8_scalar_seal import digest
import p05_full32_metric_b8_traceless_block as B
from p05_full32_metric_b8_traceless_shapovalov import Plan,e_read,read_highs

CAP=15_000_000


def archived_proof(root,F,h,m):
    """Bind an already solved (possibly capped at descent) highest chart."""
    out={}
    for name,key in (("E","left_multiplicity"),("R","right_multiplicity")):
        src=root/f"{name}-highest.in"
        dst=src.with_suffix(".out")
        head,minor,*rows=dst.read_text().splitlines()
        n,nr,r,ins,live,work,lg,det=map(int,head.split())
        assert n-r==len(rows)==m[key] and det
        l=list(map(int,minor.split()))
        assert len(l)==2*r and len(set(l[::2]))==len(set(l[1::2]))==r
        nr0=int(src.open().readline().split()[1])
        assert nr==nr0
        basis=[tuple(map(int,row.split())) for row in rows]
        ids=[row[0] for row in basis]
        assert len(set(ids))==len(ids)
        for i,row in enumerate(basis):
            assert tuple(row[j+1] for j in ids)==tuple(int(i==k) for k in range(len(ids)))
        checks=0
        with src.open() as f:
            next(f)
            for q in f:
                a=list(map(int,q.split()))
                assert a[0]*2+1==len(a)
                for row in basis:
                    assert not sum(row[k+1]*v for k,v in zip(a[1::2],a[2::2]))%B.P
                checks+=1
        assert checks==nr
        out[name]=dict(input_sha256=digest(src),output_sha256=digest(dst),
            weight_size=n,rank=r,highest_multiplicity=n-r,minor=det,all_rows_rechecked=checks)
    return out


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workdir",type=Path,required=True)
    p.add_argument("--archived-solves",type=Path,action="append",required=True)
    p.add_argument("--weights",nargs="+",required=True)
    p.add_argument("--prefix",type=Path)
    p.add_argument("--audit-first",action="store_true")
    p.add_argument("--compact-clip",action="store_true")
    p.add_argument("--contract-vector",action="store_true")
    p.add_argument("--contract-after-boost",action="store_true")
    p.add_argument("--carry-local-budget",action="store_true")
    x=p.parse_args()
    folder=B.D.R.DIR
    base=folder/"p05_full32_metric_b8_traceless_block-20261203.json"
    words=folder/"p05_full32_metric_b8_traceless_shapovalov-20261203.json"
    scalar=folder/"p05_full32_metric_b8_scalar_block-20261203.json"
    chart=folder/"p05_full32_metric_top_chart-20261203.json"
    ba,wo,sr,ch=[json.loads(f.read_bytes()) for f in (base,words,scalar,chart)]
    assert wo["bound_base_sha256"]==digest(base)
    assert wo["scalar_sha256"]==digest(scalar) and wo["chart_sha256"]==digest(chart)
    saved={}
    older={}
    for block in ba["blocks"]:
        w=block["weight"]
        older[w]=block["proof"]
        saved[w]={tuple(z[k] for k in ("left","right")):c for z,c in
            zip(block["proof"]["normalized_projection_pairings"],block["columns"],strict=True)}
    for c in wo["new_columns"]:
        u=(c["left"],c["right"])
        assert u not in saved[wo["weight"]]
        saved[wo["weight"]][u]=c["column"]
    out=dict(schema="p05-traceless-word-slices-v1",bind={f.name:digest(f) for f in (base,words,scalar,chart)},
             blocks=[],runs=[])
    if x.prefix:
        pr=json.loads(x.prefix.read_bytes())
        assert pr["bind"]==out["bind"]
        out["blocks"]=pr["blocks"]
        out["prefix"]=digest(x.prefix)
    union={k:d.copy() for k,d in saved.items()}
    for b in out["blocks"]:
        w=b["weight"]
        z=union.setdefault(w,{})
        for c in b["new_columns"]:
            u=(c["left"],c["right"])
            assert u not in z
            z[u]=c["column"]
    I={''.join(map(str,m["highest_weight"])):m for m in ba["inventory"]}
    start=monotonic()
    F=B.Frame()
    data=list(map(B.decompose_label,ch["chart_rows"]))
    vs={v for _,r in data for v,_ in r}
    ws={sum(B.WW[t] for t in k[:4])+F.geo["vweights"][k[4]] for v in vs for k in F.arg(v)}
    work=x.workdir
    work.mkdir(exist_ok=False)
    exe=work/"solve"
    def seal():
        cols=[c for b in union.values() for c in b.values()]
        out["total_columns"]=len(cols)
        out["complete_types"]=[w for w in I if len(union.get(w,()))==I[w]["pairings"]]
        out["first_two_complete"]=all(w[0]!="2" or (w in out["complete_types"]) for w in I)
        out["ranks"]=B.rollup(cols,sr)
        out["elapsed"]=monotonic()-start
        dest=work/"progress.json"
        tmp=work/"progress.tmp"
        tmp.write_text(json.dumps(out,indent=2)+"\n")
        tmp.replace(dest)
    for w in x.weights:
        h=tuple(map(int,w))
        assert h[0]>=2 and w in I
        info=I[w]
        left=info["left_multiplicity"];right=info["right_multiplicity"]
        all_pairs={(i,j) for j in range(right) for i in range(left)}
        cache=union.setdefault(w,{})
        missing=all_pairs-set(cache)
        if not missing:raise ValueError(f"no unsealed pairs for {w}")
        t=monotonic()
        saved_root=next((q/w for q in x.archived_solves if (q/w).is_dir()),None)
        if saved_root is not None:
            pr=archived_proof(saved_root,F,h,info)
            ee,rr=read_highs(saved_root,h,F,pr)
        else:
            if not exe.exists():
                subprocess.run(["clang++","-O3","-std=c++17",str(Path(B.__file__).with_name(
                    "p05_full32_metric_top_chart.cpp")),"-o",str(exe)],check=True)
            dest=work/w
            dest.mkdir()
            ee,pr0=B.highest(F,h,left,False,dest)
            rr,pr1=B.highest(F,h,right,True,dest)
            pr={"E":pr0,"R":pr1}
        rr,norm=B.orthogonal_highs(F,rr)
        if w in older:
            for k in ("E","R"):
                assert older[w][k]["input_sha256"]==pr[k]["input_sha256"]
                assert older[w][k]["output_sha256"]==pr[k]["output_sha256"]
            assert older[w]["R_copy_normalization"]==norm
        b=dict(weight=w,previous_ids=sorted(cache),new_columns=[],highest=pr,right_copy_normalization=norm)
        out["blocks"].append(b)
        literal_r=literal_e=0
        prior_r=prior_e=0
        if x.carry_local_budget:
            prior_r=sum(q["R_moves"] for q in out["blocks"][:-1] if q["weight"]==w)
            prior_e=sum(q["E_moves"] for q in out["blocks"][:-1] if q["weight"]==w)
        b.update(prior_R_moves=prior_r,prior_E_moves=prior_e,compact_clip=x.compact_clip)
        try:
            plan=Plan(F,h,ws)
            b["plan"]=plan.stats()
            for j in sorted({j for _,j in missing}):
                if x.contract_after_boost:
                    from p05_full32_metric_b8_traceless_compact_clip import read_after_boost
                    r,prr=read_after_boost(plan,rr[j],vs,CAP-prior_r-literal_r)
                elif x.compact_clip:
                    from p05_full32_metric_b8_traceless_compact_clip import read_compact
                    r,prr=read_compact(plan,rr[j],vs,CAP-prior_r-literal_r,x.contract_vector)
                else:
                    r,prr=plan.read(rr[j],vs,CAP-prior_r-literal_r)
                literal_r+=prr["literal_moves"]
                if x.audit_first and "control" not in b:
                    u=plan.literal_gram_check(rr[j],r,CAP-prior_r-literal_r)
                    if u:
                        literal_r+=u["moves"]
                        b["control"]=u
                for i in sorted(i for i,k in missing if j==k):
                    col,pre=e_read(F,plan,ee[i],data,r,CAP-prior_e-literal_e)
                    literal_e+=pre["literal_moves"]
                    cache[i,j]=col
                    b["new_columns"].append(dict(left=i,right=j,column=col,R=prr,E=pre))
                    seal()
        except RuntimeError as exc:
            if "cap" not in str(exc):raise
            b["capped"]=str(exc)
        b.update(R_moves=literal_r,E_moves=literal_e,elapsed=monotonic()-t,complete=set(cache)==all_pairs)
        seal()
        print(w,"new",len(b["new_columns"]),"complete",b["complete"],"R/E",literal_r,literal_e,
              "cap",b.get("capped"),"ranks",{k:v["rank"] for k,v in out["ranks"].items() if isinstance(v,dict)},
              file=sys.stderr,flush=True)
        if out["ranks"]["joint_with_controls"]["rank"]==42:break
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
