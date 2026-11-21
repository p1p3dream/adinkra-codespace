#!/usr/bin/env python3
"""Verify the off-cone ordinary G4 rank on the two remaining Weyl directions."""
from argparse import ArgumentParser
import json
from pathlib import Path
import numpy as np

from audit_ordinary_null_weyl_rank import rank
from reconstruct_physical_x5_scalar_candidates import bounded_fraction
from replay_ordinary_null_weyl_dependencies import sha


def main():
    a=ArgumentParser(description=__doc__)
    for k in ("prior","plan","gpu","log","out"):a.add_argument(k,type=Path)
    p=a.parse_args()
    prior=json.loads(p.prior.read_text())
    plan=json.loads((p.plan/"sealed-plan.json").read_text())
    assert prior["schema"]=="11d-frozen-ordinary-generic-after-trace-deflation-v1"
    assert prior["exact_global_Weyl_descent_inside_null_joint_kernel_dimension"]==2
    assert prior["remaining_span_before_generic_matter"]==[
        [[1,8,0],[2,-4,0],[15,-1,0],[16,1,0],[17,1,0],[18,-1,0]],[[15,-1,0],[17,1,0]]]
    assert (p.gpu/"finished_utc").is_file() and plan["chart"]==[1,1]+[0]*9 and plan["p_squared"]==1
    md=plan["full_chart_routes"]
    assert all(md[c]["route_sha256"]==sha(p.plan/f"full-{c}.txt") for c in ("null","space"))
    data=[json.loads(s) for s in p.log.read_text().splitlines()]
    assert len(data)==4
    arrays={};digests={}
    for p1,case in enumerate(("null","space")):
        for j in range(2):
            r=data[2*p1+j]
            assert r["prime"]==1073741783 and not r["errors"] and r["ordinal"]==j and r["chart_B5_p1"]==p1
            assert r["routes"]==md[case]["routes"]
            f=p.gpu/f"full-{p1}-{j}.rows"
            a=np.frombuffer(f.read_bytes(),dtype="<u4").reshape(4096,2).astype(np.int64)
            assert np.all(a<r["prime"])
            if p1==0:assert r["leading_residual"]==0 and not np.any(a)
            arrays[p1,j]=a
            digests[f.name]=sha(f)
    prime=1073741783
    a=np.stack([arrays[1,j] for j in range(2)],axis=1)
    rows,col,d=rank(a,prime)
    ri,ci,e=rank(a[np.ix_(rows,col)],prime)
    assert len(col) and ri==ci==list(range(len(col))) and d==e and any(d)
    line=None
    if len(col)==1:
        j=1-col[0]
        x,y=map(int,a[rows[0],col[0]])
        z,t=map(int,a[rows[0],j])
        inv=pow((x*x+y*y)%prime,-1,prime)
        ratio=((z*x+t*y)*inv%prime,(t*x-z*y)*inv%prime)
        lift=[bounded_fraction(v,prime) for v in ratio]
        line={"dependent_column":j,"pivot_column":col[0],"modular_ratio":ratio,
              "single_field_reconstructed_ratio_not_an_identity":[str(x) for x in lift]}
    r={"schema":"11d-generic-ordinary-G4-two-direction-spacelike-rank-v1","inputs":{
             "rank_76_prior_sha256":sha(p.prior),"route_plan_sha256":sha(p.plan/"sealed-plan.json"),
             "gpu_run_sha256":sha(p.log),"projected_rows_sha256":digests},
       "scope":"Necessary scalar-preserving strict ordinary descent in the fixed 77 constant-coefficient family. No frozen quotient construction.",
       "full_spacelike_four_form_projected_rank":len(col),
       "minor":{"prime":prime,"buckets":rows,"columns":col,"determinant":d},
       "generic_fixed_family_joint_rank_lower_bound":75+len(col),
       "generic_fixed_family_joint_rank_exact":77 if len(col)==2 else None,
       "unverified_projected_relation":line,
       "controls":[x["leading_residual"] for x in data[:2]]}
    with p.out.open("x") as f:json.dump(r,f,indent=2,sort_keys=True);f.write("\n")
    print("Full off-cone G4 rank",len(col),"generic 77-column lower bound",75+len(col))


if __name__=="__main__":
    main()
