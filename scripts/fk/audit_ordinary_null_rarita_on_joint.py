#!/usr/bin/env python3
"""Find the projected compensated Rarita kernel on certified Weyl/G4 combinations."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from audit_ordinary_null_weyl_rank import rank
from audit_ordinary_null_fourform_on_weyl import flatten,lift
from continue_ordinary_null_joint_from_fourform import accept,write
from extend_ordinary_weyl_null_prime_replay import check,rows,solve
from replay_ordinary_null_weyl_dependencies import P,sha


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("weyl","g4","rarita","routes","tables","schedule","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    w=json.loads(a.weyl.read_text())
    g=json.loads(a.g4.read_text())
    pro=json.loads((a.routes/"compiled.json").read_text())
    assert pro["schema"]=="11d-strict-ordinary-null-Rarita-compensated-probes-v1"
    assert pro["probes"][3]["combined_routes"]==0
    routes=[a.routes/f"probe-{i}.txt" for i in range(3)]
    for i,r in enumerate(routes):
        assert pro["probes"][i]["sha256"]==sha(r) and pro["probes"][i]["combined_routes"]>0
    available={}
    samples={}
    for v in g["basis"]:
        j=v["free_column"]
        known=v["four_form"]
        assert known["literal_identity"] and known["sha256"]==sha(Path(known["receipt"]))
        if known["exact_zero_null_source"]:
            available[j]=v
            samples[j]={p:[(np.zeros((4096,2),dtype=np.int64),None)]*3 for p in P}
            continue
        paths=[a.rarita/f"dep{j}/probe{i}/accepted.json" for i in range(3)]
        if not all(p.is_file() for p in paths):continue
        records=[json.loads(p.read_text()) for p in paths]
        dirs=[Path(r["receipt"]).parent for r in records]
        assert all(accept(d,v,r,"rarita",a.tables,a.schedule)==record
                   for d,r,record in zip(dirs,routes,records))
        available[j]=v
        samples[j]={p:[rows(d,p,0) for d in dirs] for p in P}
    cols=sorted(available)
    assert cols
    rank_rows={}
    matrices={}
    for p in P:
        M=np.stack([np.concatenate([m for m,_ in samples[j][p]],axis=0) for j in cols],axis=1)
        rr,cc,det=rank(M,p)
        if cc:
            ri,ci,d=rank(M[np.ix_(rr,cc)],p)
            assert ri==ci==list(range(len(cc))) and d==det and any(det)
        rank_rows[p]={"rank":len(cc),"ordered_columns":[cols[i] for i in cc],
                      "selected_rows":rr,"minor":det,
                      "probe_row_sha256":{j:[h for _,h in samples[j][p]] for j in cols}}
        matrices[p]=M
    n=max(r["rank"] for r in rank_rows.values())
    best=next(x for x in rank_rows.values() if x["rank"]==n)
    pi=[cols.index(j) for j in best["ordered_columns"]]
    common=[p for p,r in rank_rows.items() if r["ordered_columns"]==best["ordered_columns"]]
    synth=[];failed=[]
    if len(common)>=3:
        inv={p:solve(matrices[p],p,pi,rank_rows[p]["selected_rows"]) for p in common}
        for i,j in enumerate(cols):
            if i in pi:continue
            c=lift(inv,common,pi,i)
            if c is None:
                failed.append(j)
                continue
            coord=flatten({i:[[i,1,0]] for i in range(len(cols))},c)
            if not all(check(matrices[p],p,coord) for p in P):
                failed.append(j)
                continue
            synth.append({"free_column":j,
                          "vector":flatten({i:available[k]["vector"] for i,k in enumerate(cols)},c),
                          "exact_source_zero_by_linearity":all(available[cols[k]]["four_form"]["exact_zero_null_source"]
                                                               for k,_,_ in coord),
                          "coordinates_in_verified_joint_kernel":[[cols[k],x,y] for k,x,y in coord]})
    result={"schema":"11d-ordinary-null-three-sector-projected-kernel-v1","covered_free_columns":cols,
            "full_weyl_G4_kernel":g["g4_rank_exact"] is not None,
            "rarita_additional_rank_lower_bound":n,
            "joint_rank_lower_bound":w["rank_characteristic_zero"]+g["g4_rank_lower_bound"]+n,
            "unmeasured":sorted({v["free_column"] for v in g["basis"]}-set(cols)),
            "projected_minors":rank_rows,"vectors":synth,"failed_lifts":failed,
            "Weyl_sha256":sha(a.weyl),"G4_sha256":sha(a.g4),"Rarita_sha256":sha(a.routes/"compiled.json"),
            "scope":"Ordinary null descent only; nontrivial projected links must pass all literal Rarita covectors."}
    write(a.output,result)
    print("Rarita",len(cols),"basis directions covered, additional rank",n,
          "joint rank lower bound",result["joint_rank_lower_bound"],"failed lifts",failed)


if __name__=="__main__":
    main()
