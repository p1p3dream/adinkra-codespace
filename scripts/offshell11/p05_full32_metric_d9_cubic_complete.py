#!/usr/bin/env python3
"""Source-independent D9 cubic-image continuation on the frozen 42 rows."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
from time import monotonic
import json
import subprocess
import numpy as np

import p05_full32_metric_d9_cubic_image as M
import p05_full32_metric_d9_cubic_promote as E
import p05_full32_metric_d9_remaining_orbits as O
import p05_full32_metric_c10_vector_dual_restart as N

J,X,V,T,S,B,W,P=M.J,M.X,M.V,M.T,M.S,M.B,M.W,M.P
D=T.D
FIT=O.FIT
MISS="80160d6b404998dd3e20a0a961bb04441bbebec6d6e9945cfb36e98b2b0125ae"
SCREEN="8c5a474ee2d85faa6eafb42e5411c52c69f196d12f46c9f634cbc9038083565d"
Z=(0,0)


def data():
    d=D.S.D.R.DIR
    f=d/"p05_full32_metric_d9_cubic_fit-20261203.json"
    a=d/"p05_full32_metric_d9_remaining_orbits-20261203.json"
    assert V.L.digest(f)==FIT and V.L.digest(a)==MISS
    fit=json.loads(f.read_text());miss=json.loads(a.read_text())
    words,Y,old=M.data()
    for c in fit["columns"]:
        for row,v in zip(old,c["full"],strict=True):row.append(S.D.gaussian(v))
    for row in [*miss["batches"][0]["covered"],miss["first_mismatch"]]:
        assert row["index"]==len(words)-39
        words.append(tuple(row["word"]));Y.append(S.D.gaussian(row["source"]))
        old.append(list(map(S.D.gaussian,row["full"])))
    assert len(words)==len(set(words))==42
    f0=json.loads((d/"p05_full32_metric_d9_cubic_fit-20261203-audit.json").read_text())
    piv=f0["pivot_rows"];pc=fit["membership"]["pivot_columns"]
    assert pc==list(range(1,8)) and all(0<=i<39 for i in piv)
    Qr=[]
    for row in old:
        rr=X.membership([[old[i][j] for j in pc] for i in piv],[row[j] for j in pc])
        assert rr["source_in_span"]
        a=list(map(S.D.gaussian,rr["exact_combination_on_pivot_rows"]))
        Qr.append(a)
    return words,Y,old,piv,Qr,fit,miss


def save(path,x,t):
    x["seconds"]=monotonic()-t
    p=path.with_suffix(".part")
    p.write_text(json.dumps(x,indent=2)+"\n");p.replace(path)


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("first",type=Path);ap.add_argument("work",type=Path)
    z=ap.parse_args();t=monotonic()
    z.work.mkdir(exist_ok=False)
    base=z.first/"receipt.json"
    assert V.L.digest(base)==SCREEN
    p=json.loads(base.read_text())
    w,Y,old,piv,Qr,fit,miss=data()
    source=[D.mod(v) for v in Y];r=J.quotient(source,Qr,piv)
    initial=[[D.mod(v) for v in a] for a in zip(*old)]
    kern=J.quotient(initial[0],Qr,piv)
    Bq=[]
    if any(kern):assert J.admit(kern,Bq)[0]
    assert any(J.reduce2(r,Bq)[0])
    BC=[]
    for a in initial[-2:]:assert J.admit(a,BC)[0]
    allmod=initial.copy()
    M.patch_weights()
    f=M.Frame();ps=M.packets(f,w)
    unique,back=J.packet_compress(ps)
    prior_ids={tuple(r["id"]) for r in fit["columns"]}
    prev_multiplicities={}
    for block in p["blocks"]:
        h=tuple(block["weight_doubled"])
        for q in block["evaluated"]:
            prev_multiplicities[(*h,*q["id"])]=q
    todo=[]
    for q in p["cubic_inventory"]:
        h=tuple(q["highest_doubled"])
        wanted=[a for a in q["ids"] if (*h,*a) not in prev_multiplicities]
        if not wanted:continue
        q["selected_ids"]=wanted
        q["frozen_preflight"]=V.estimate(tuple(Q(a,2) for a in h),ps)
        todo.append(q)
    todo.sort(key=lambda q:(q["exterior_slice"]>13000,
                             q["frozen_preflight"][0]*q["exterior_slice"]))
    out=dict(schema="p05-d9-cubic-complete-projection-frozen42-v1",fit=FIT,failed_witness=MISS,
        prior_screen=SCREEN,disjoint_target=w,words_inherited=39,manifest_indices=[0,1,2],pivots=piv,
        exact_quotient=[[D.stringify(a) for a in q] for q in Qr],exact_source=[D.stringify(a) for a in Y],
        prior_kernel_column_retained=True,prior_kernel_read_mod=kern,mod_quotient_source=r,
        initial_cubic_basis=sorted(prior_ids),initial_cubic_image_lower_bound=2,
        packets=len(ps),distinct_right_packets=len(unique),todo=todo,blocks=[],parked=[],
        cubic_basis=[],quotient_basis=[],projected_cubic_rank_lower=2,target_hit=False)
    rec=z.work/"receipt.json";save(rec,out,t)
    here=Path(__file__)
    for n,e in (("p05_full32_metric_c10_dual_read.cpp","dual"),("p05_full32_metric_top_chart.cpp","solve")):
        subprocess.run(["clang++","-O3","-std=c++17",here.with_name(n),"-o",z.work/e],check=True)
    for q in todo:
        h=tuple(q["highest_doubled"]);H=tuple(Q(a,2) for a in h)
        nm="".join(map(str,h))
        b=dict(doubled_highest=h,evaluated=[])
        out["blocks"].append(b)
        if q["exterior_slice"]>13000:
            b["cap"]=dict(kind="highest slice columns",actual=q["exterior_slice"],limit=13000)
            out["parked"].append(h);save(rec,out,t);continue
        save(rec,out,t)
        try:
            if not q["frozen_preflight"][0]:
                b["weight_zero_ids"]=q["selected_ids"];continue
            e,ep=M.highest(f,q,False,z.work)
            u,up=M.highest(f,q,True,z.work)
            b["highest"]=[ep,up]
            plan=V.F.FactoredPlan(f,H,{p[2] for p in unique})
            p0=z.work/(nm+"-tree.json")
            p0.write_text(json.dumps(plan.path)+"\n")
            b["tree_sha256"]=V.L.digest(p0)
            rc={}
            for i,j in q["selected_ids"]:
                if j not in rc:
                    rr,rp=J.right_read(f,plan,u[j],ps,unique,back)
                    rc[j]=(N.zero_support(ps,plan,rr),rp)
                cv,rp=rc[j]
                col,dual=M.native(f,plan,e[i],cv,ps,str(z.work/"dual"),len(w),z.work/(nm+f"-{i}-{j}.in"))
                a=dict(id=[i,j],right=rp,left=dual)
                b["evaluated"].append(a)
                if col is None:
                    b["cap"]=dual;out["parked"].append(h);break
                t0=J.quotient(col,Qr,piv)
                gain,cp,_=J.admit(col,BC)
                gainq,qp,_=J.admit(t0,Bq)
                a.update(full=col,quotient=t0,cubic_pivot=cp,quotient_pivot=qp)
                if gain:out["cubic_basis"].append([*h,i,j])
                if gainq:out["quotient_basis"].append([*h,i,j])
                allmod.append(col)
                out["projected_cubic_rank_lower"]=len(BC)
                out["target_hit"]=not any(J.reduce2(r,Bq)[0])
                save(rec,out,t)
                if len(BC)==12:break
            if len(BC)==12:break
        except (RuntimeError,subprocess.CalledProcessError) as err:
            b["cap"]=str(err)
            out["parked"].append(h)
        finally:save(rec,out,t)
    out["joint_minor"]=B.minor(np.array(allmod,dtype=np.int64).T)
    out["augmented_minor"]=B.minor(np.array([*allmod,source],dtype=np.int64).T)
    out["tested_new_pairs"]=sum("full" in q for b in out["blocks"] for q in b["evaluated"])
    save(rec,out,t)
    print(json.dumps({k:out[k] for k in ("tested_new_pairs","projected_cubic_rank_lower","target_hit",
         "cubic_basis","quotient_basis","parked","seconds")},indent=2))


if __name__=="__main__":
    main()
