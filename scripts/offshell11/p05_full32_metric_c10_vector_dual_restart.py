#!/usr/bin/env python3
"""Memoized transposed exterior read for frozen theta-nine vector copies."""
from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from time import monotonic
import json
import shutil
import subprocess

import numpy as np

import p05_full32_metric_c10_vector_fixed_block as J

X,V,B,S,P=J.X,J.V,J.B,J.S,J.P
PRIOR="5c651c12ef0d3fcf80ece5bb58f4eb4940f28172273283dc7525c99534c9c98c"
AID="6843c951a33e28a725158ab9fc5b89f31805625dcc6170d4dcd10428deb064ac"


def highest_saved(f,root,h,cert,right):
    m=B.ew(tuple(2*i for i in h))
    ids=f.basis(m) if right else V.exterior(m,h)
    path=root/("R.in" if right else "E.in")
    out=path.with_suffix(".out")
    assert V.L.digest(path)==cert["input"] and V.L.digest(out)==cert["output"]
    rows=out.read_text().splitlines()[2:]
    ks=[]
    for q,j in zip(rows,cert["pivot_free"],strict=True):
        a,*coef=map(int,q.split())
        assert a==j and coef[a]==1 and len(coef)==len(ids)
        ks.append({k:c for k,c in zip(ids,coef) if c})
    assert [len(k) for k in ks]==cert["supports"]
    return ks


def zero_support(ps,plan,rr):
    rows=defaultdict(dict)
    for n,d in rr.items():
        for k,c in d.items():
            i,w,t,p,q,gs=ps[k]
            row=rows[i,n]
            for m,a in q.items():B.push(row,m,c*a)
    return rows


def ext_control(f,plan,e,rows):
    # Signed direct/adjoint pairing on a depth-one word, on the actual
    # archived high support. Does not evaluate a prior physical row.
    j=next(j for j,(_,p,r) in enumerate(plan.path) if p==0)
    r=plan.path[j][2];z={}
    for m,c in e.items():
        for o,d in B.B.ext_act(m,f.F.down[r]).items():B.push(z,o,c*d)
    assert z
    keys=sorted(z)[:9]
    bra={k:(i+1) for i,k in enumerate(keys)}
    val=sum(c*z[k] for k,c in bra.items())%P
    if not val:
        bra={keys[0]:1};val=z[keys[0]]
    rev=B.B.mat_list(f.F.roots[-V.ROOTS[r]].T)
    x={}
    for m,c in bra.items():
        for k,a in B.B.ext_act(m,rev).items():B.push(x,k,c*a)
    assert val==sum(c*e.get(m,0) for m,c in x.items())%P!=0
    return j,bra,val


def native(f,plan,e,rows,exe,nrows,packet):
    j,bra,val=ext_control(f,plan,e,rows)
    n_input=sum(map(len,rows.values()))+len(bra)
    with packet.open("w") as f0:
        f0.write(f"{len(plan.path)} {nrows+1} {len(e)} {n_input}\n")
        for r in V.ROOTS:
            for d in B.B.mat_list(f.F.roots[-r].T):
                f0.write(str(len(d))+" "+ " ".join(f"{i} {c}" for i,c in d)+"\n")
        for _,p,g in plan.path:f0.write(f"{p} {g}\n")
        for m,c in sorted(e.items()):f0.write(f"{m} {c}\n")
        for m,x in bra.items():f0.write(f"{nrows} {j} {m} {x}\n")
        for (i,t),r in sorted(rows.items()):
            for m,c in sorted(r.items()):f0.write(f"{i} {t} {m} {c}\n")
    with packet.open("rb") as fi:
        a=subprocess.run([exe],stdin=fi,capture_output=True,check=True)
    lines=a.stdout.decode().splitlines()
    state,*x=lines[0].split()
    stat=dict(zip(("moves","memo","hits","processed_queries"),map(int,x[:4])))
    out=dict(status=state,control=dict(node=j,packets=len(bra),direct_value=val),
             work=stat,queries=n_input,packet_sha256=V.L.digest(packet))
    if state!="ok":
        out["cap_node"],out["cap_mask"]=map(int,x[4:])
        return None,out
    z=list(map(int,lines[1].split()))
    assert len(z)==nrows+1 and z[-1]==val
    return z[:-1],out


def pairbasis(z):
    basis=[]
    measured=[]
    for b in z["blocks"]:
        for v in b["evaluated"]:
            q=v["quotient"]
            a,p,w=J.admit(q,basis)
            if a:measured.append((b["weight"],v["id"]))
    assert len(basis)==3
    return basis,measured


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("work",type=Path)
    z=p.parse_args();start=monotonic()
    z.work.mkdir(exist_ok=False)
    prior=z.archive/"receipt.json"
    assert V.L.digest(prior)==PRIOR
    aa=json.loads(prior.read_text())
    words,Y,oldC,piv,Qr,Yq,oldmap=J.data()
    yq=[S.B.mod(q) for q in Yq]
    f=V.Frame()
    args=V.packets(f,words,range(len(words)))
    pp,bk=J.packet_compress(args)
    assert len(args)==aa["packet_count"] and len(pp)==aa["distinct_right_packets"]
    prior_basis,measured=pairbasis(aa)
    res=dict(schema="p05-frozen-c10-vector-dual-restart-v1",parent=PRIOR,
      quotient_source=yq,prior_basis=measured,right_packets_stored_in_parent=False,
      blocks=[],new_basis=[],target_hit=False)
    receipt=z.work/"receipt.json"
    def save():
        res["seconds"]=monotonic()-start
        tmp=receipt.with_suffix(".part")
        tmp.write_text(json.dumps(res,indent=2)+"\n")
        tmp.replace(receipt)
    save()
    subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
      "p05_full32_metric_c10_dual_read.cpp")),"-o",str(z.work/"dual")],check=True)
    shutil.copy2(z.archive/"solve",z.work/"solve")
    block=aa["blocks"][-1]
    a=next(a for a in aa["inventory"] if a["highest_weight"]==block["weight"])
    assert a["highest_weight"]==[2,2,2,2,0]
    todo=[a]+[q for q in aa["inventory"] if q["highest_weight"] not in
           [c["weight"] for c in aa["blocks"]] and q["exterior_slice"]<=13000]
    for a in todo:
        h=tuple(a["highest_weight"])
        group=dict(weight=h,evaluated=[],preflight=[])
        res["blocks"].append(group);save()
        try:
            if h==(2,2,2,2,0):
                E=highest_saved(f,z.archive/"22220",h,block["highest"][0],False)
                R=highest_saved(f,z.archive/"22220",h,block["highest"][1],True)
                group["highest_source"]="parent saved pivots, no solver"
            else:
                E,ep=V.highest(f,a,False,z.work)
                R,rp=V.highest(f,a,True,z.work)
                group["highest"]=[ep,rp]
            plan=V.F.FactoredPlan(f,h,{p[2] for p in pp})
            max_h={}
            plan_short=[(int(w),int(p),int(r)) for w,p,r in plan.path]
            oldcols=0;cap=None
            for j,r in enumerate(R):
                rr,rc=J.right_read(f,plan,r,args,pp,bk)
                if h==(2,2,2,2,0):assert rc==block["right"][0]
                rf=z.work/("".join(map(str,h))+f"-right-{j}.json")
                rf.write_text(json.dumps(dict(rc=rc,selected_tree=plan_short,rhs=rr))+"\n")
                rows=zero_support(args,plan,rr)
                group["preflight"].append(dict(right_id=j,distinct_weight_packets=len(pp),
                           rhs_entries=sum(map(len,rr.values())), row_covector_entries=sum(map(len,rows.values())),
                           right_input_sha256=V.L.digest(rf),right_work=rc))
                for i,e in enumerate(E):
                    base=z.work/("".join(map(str,h))+f"-dual-{i}-{j}.in")
                    col,cert=native(f,plan,e,rows,str(z.work/"dual"),len(words),base)
                    desc=dict(id=[i,j],dual=cert)
                    group["evaluated"].append(desc)
                    if col is None:
                        cap=dict(weight=h,id=[i,j],phase=cert["status"],stats=cert["work"],
                                 node=cert["cap_node"],mask=cert["cap_mask"])
                        break
                    v=J.quotient(col,Qr,piv)
                    b,p0,s=J.admit(v,prior_basis)
                    desc.update(full=col,quotient=v,pivot=p0)
                    oldcols+=1
                    if b:res["new_basis"].append([*h,i,j])
                    res["target_hit"]=not any(J.reduce2(yq,prior_basis)[0])
                    save()
                    if res["target_hit"]:break
                if cap or res["target_hit"]:break
            group["complete_columns"]=oldcols
            if cap:
                group["cap"]=cap
                if h!=(2,2,2,2,0):
                    res["final_cap"]=cap
                    break
                res["parked_22220"]=True
            if res["target_hit"]:break
        except (RuntimeError,subprocess.CalledProcessError) as exc:
            res["final_cap"]=dict(weight=h,phase=str(exc))
            break
        finally:save()
    save()
    print(json.dumps(dict(group_checks=[dict(weight=a["weight"],cols=a.get("complete_columns"),
         cap=a.get("cap")) for a in res["blocks"]],new_basis=res["new_basis"],
         target_hit=res["target_hit"],final_cap=res.get("final_cap"),seconds=res["seconds"]),indent=2))


if __name__=="__main__":
    main()
