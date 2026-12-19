#!/usr/bin/env python3
"""Bounded two-form continuation to the first residual inclusion."""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
from time import monotonic
import json
import subprocess
import sys
import numpy as np

import p05_full32_metric_b8_two_form_pilot as P0
import p05_full32_metric_b8_traceless_shapovalov as Sh
from p05_full32_metric_b8_traceless_shared import shared_left
from p05_full32_metric_b8_scalar_seal import determinant,digest

B,W,P,CAP=P0.B,P0.W,P0.P,P0.CAP
FactoredPlan,factored_read_right=P0.FactoredPlan,P0.factored_read_right


from p05_full32_metric_b8_two_form_continue import orthogonal


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument("--workdir",type=Path,required=True)
    ap.add_argument("--weights",nargs="+",required=True)
    ap.add_argument("--prefix",type=Path)
    a=ap.parse_args();root=a.workdir;root.mkdir(exist_ok=False)
    start=monotonic();d=B.D.R.DIR
    chart=d/"p05_full32_metric_top_chart-20261203.json"
    quo=d/"p05_full32_metric_b8_frontier_quotient-20261203.json"
    pilot=d/"p05_full32_metric_b8_two_form_pilot-20261203.json"
    prior=d/"p05_full32_metric_b8_two_form_continue-20261203.json"
    hist=json.loads(prior.read_bytes())
    pa=json.loads(pilot.read_bytes());q=json.loads(quo.read_bytes())
    assert pa["inputs"][quo.name]==digest(quo) and pa["inputs"][chart.name]==digest(chart)
    old,r=P0.true_join(d)
    Q=np.array(q["annihilating_rows"],dtype=np.int64)
    c=np.array(pa["full_column"],dtype=np.int64)
    v=Q@c%P
    assert not (Q@old%P).any() and v.tolist()==pa["quotient"]
    p=int(np.flatnonzero(v)[0]);w=pow(int(v[p]),-1,P)
    ids=[i for i in range(4) if i!=p]
    R=(Q[ids] - (v[ids]*w%P)[:,None]*Q[p])%P
    initial=np.column_stack((old,c))
    assert not (R@initial%P).any() and B.minor(R)["rank"]==3
    u=R@r%P
    assert u.any()
    assert np.array_equal(R,np.array(hist["quotient_rows"],dtype=np.int64))
    preceding=[z for b in hist["blocks"] for z in b["columns"]]
    hu=np.asarray([z["column"] for z in preceding],dtype=np.int64).T
    gain=next(z for z in preceding if z["post_pilot_quotient"]==[0,15657,12443])
    vg=R@np.asarray(gain["column"],dtype=np.int64)%P
    p2=1
    ids2=(0,2)
    R=(R[list(ids2)]-(vg[list(ids2)]*pow(int(vg[p2]),-1,P)%P)[:,None]*R[p2])%P
    initial=np.column_stack((initial,hu))
    assert not (R@initial%P).any() and B.minor(R)["rank"]==2
    u=R@r%P
    assert u.tolist()==[0,26963] and R[0,2]==1 and not np.delete(R[0],2).any()
    out=dict(schema="p05-two-form-two-row-quotient-v1",inputs={f.name:digest(f) for f in (chart,quo,pilot,prior)},
             quotient_rows=R.tolist(),prior_middle_pivot=int(vg[p2]),residual_quotient=u.tolist(),blocks=[])
    if a.prefix:
        prev=json.loads(a.prefix.read_bytes())
        assert prev["inputs"]==out["inputs"] and prev["quotient_rows"]==out["quotient_rows"]
        out["blocks"]=prev["blocks"]
        out["prefix_sha256"]=digest(a.prefix)
    F=P0.TwoFrame()
    Sh.weyl=P0.bivector_weyl
    W.checks_invariance(F)
    labs=json.loads(chart.read_bytes())["chart_rows"]
    packets,ncheck=W.LiteralWeyl(F).packets(labs,range(42))
    targets={k[2] for k in packets}
    out["checked_inverse_packets"]=ncheck
    sealed={q["weight"] for q in hist["blocks"]}|{q["weight"] for q in out["blocks"]}|{"33100"}
    inventory={''.join(map(str,a["highest_weight"])):a for a in pa["inventory"]}
    exe=root/"solve"
    subprocess.run(["clang++","-O3","-std=c++17",str(Path(__file__).with_name(
        "p05_full32_metric_top_chart.cpp")),"-o",str(exe)],check=True)
    def seal():
        records=[z for b in out["blocks"] for z in b["columns"]]
        cols=np.asarray([z["column"] for z in records],dtype=np.int64).T if records else np.zeros((42,0),dtype=np.int64)
        M=np.column_stack((initial,cols))
        A=np.column_stack((M,r))
        q=R@cols%P
        qm=B.minor(q) if records else dict(rank=0)
        qa=B.minor(np.column_stack((q,u)))
        top=B.minor(M)
        aa=B.minor(A)
        jj=B.minor(M[:7])
        assert top["rank"]==40+qm["rank"] and aa["rank"]==40+qa["rank"]
        if top["rank"]:
            z=top;assert determinant(M[np.ix_(z["rows"],z["cols"])],P)==z["determinant"]
        for i,z in enumerate(records):z["two_row_quotient"]=q[:,i].tolist()
        out.update(join=top,augmented=aa,diagonal=jj,quotient_minor=qm,quotient_augmented=qa,
                   diagonal_preserving_mod_rank=top["rank"]-jj["rank"],
                   new_columns=len(records),elapsed=monotonic()-start,
                   exact_full_unit=(top["rank"]==42))
        if top["rank"]==aa["rank"]:
            e=top["rows"];j=top["cols"]
            beta=B.T.inverse(M[np.ix_(e,j)])@r[e]%P
            assert np.array_equal(M[:,j]@beta%P,r)
            out["residue_witness"]=dict(columns=j,coefficients=beta.tolist(),verified_rows=42)
        final=root/"progress.json";tmp=root/"progress.tmp"
        tmp.write_text(json.dumps(out,indent=2)+"\n");tmp.replace(final)
    for weight in a.weights:
        assert weight.startswith("3") and weight not in sealed
        t=monotonic();h=tuple(map(int,weight))
        m=inventory[weight]
        b=dict(weight=weight,columns=[],right=[])
        out["blocks"].append(b)
        mr=ml=0
        try:
            plan=FactoredPlan(F,h,targets)
            b["plan"]=plan.stats()
            folder=root/weight;folder.mkdir()
            E,ee=B.highest(F,h,m["left_multiplicity"],False,folder)
            raw,rr=B.highest(F,h,m["right_multiplicity"],True,folder)
            Z,norm=orthogonal(F,raw)
            b.update(highest={"left":ee,"right":rr},normalization=norm)
            allrhs={}
            for j,rh in enumerate(Z):
                try:
                    v,s=factored_read_right(F,plan,rh,packets,CAP-mr)
                except RuntimeError as exc:
                    if "cap" not in str(exc):raise
                    b["right_capped"]=str(exc);break
                mr+=s["moves"]
                allrhs[j]=v
                b["right"].append(dict(right=j,proof=s))
            for i,e in enumerate(E):
                if not allrhs:break
                v,s=shared_left(F,plan,e,packets,allrhs,CAP-ml)
                ml+=s["moves"]
                for j,c in sorted(v.items()):
                    b["columns"].append(dict(left=i,right=j,column=c,exterior=s))
                    seal()
                    if out["exact_full_unit"] or "residue_witness" in out:break
                if out["exact_full_unit"] or "residue_witness" in out:break
        except RuntimeError as exc:
            if "cap" not in str(exc):raise
            b["capped"]=str(exc)
        b.update(right_moves=mr,exterior_moves=ml,seconds=monotonic()-t,
                 complete=len(b["columns"])==m["pairings"])
        seal()
        print(weight,len(b["columns"]),b.get("capped"),b.get("right_capped"),
              out["join"]["rank"],out["augmented"]["rank"],file=sys.stderr,flush=True)
        if out["exact_full_unit"] or "residue_witness" in out:break
    seal()
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
