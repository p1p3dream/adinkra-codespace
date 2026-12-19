#!/usr/bin/env python3
"""Select only source columns supporting the complete modular scalar joint kernel."""

import argparse
import json
from pathlib import Path

from certify_physical_x5_joint_block_minor import PRIMES, READOUT, digest, require, selection_columns


def select(rank, manifest):
    require(rank["schema"]=="11d-physical-x5-source-gauge-degree-resolved-rank-v1"
            and rank["readout_sha256"]==READOUT and rank["source_columns"]==77,
            "wrong rank artifact")
    by_field=[]
    for p in PRIMES:
        (f,)=tuple(f for f in rank["fields"] if f["prime"]==p)
        (q,)=tuple(q for q in f["cases"] if q["gauge_source_degrees"]==[1,2,5]
                    and q["vector_zero_momenta"]==[0,1])
        by_field.append((p,q))
    if any(q["joint_rank_lower_bound"]==77 for _,q in by_field):
        return {"status":"rank-77-no-refinement","groups":[],"columns":[],
                "base_rank_by_prime":{p:q["joint_rank_lower_bound"] for p,q in by_field}}
    columns=set()
    for p,q in by_field:
        basis=q["certified_complete_modular_joint_kernel"]
        require(q["joint_rank_exhausted_in_this_prime"] and basis is not None,
                f"{p}: incomplete cubic coverage on the leading kernel")
        require(len(basis)==77-q["joint_rank_lower_bound"],f"{p}: wrong joint dimension")
        for v in basis:
            require(v and len({j for j,_,_ in v})==len(v),"invalid sparse basis")
            require(all(0<=j<77 and 0<=a<p and 0<=b<p and (a or b) for j,a,b in v),
                    "invalid basis coefficient")
        support=sorted({j for v in basis for j,_,_ in v})
        require(q["dressed_and_quartic_needed_columns"]==support,"inconsistent joint support")
        columns.update(support)
    frozen=selection_columns(manifest,44)
    groups={g:[c for c in cs if c in columns] for g,cs in sorted(frozen.items())
            if any(c in columns for c in cs)}
    require(columns=={c for cs in groups.values() for c in cs},"support missing from frozen manifest")
    return {"status":"refine","groups":list(groups),"columns":sorted(columns),"by_group":groups,
            "base_rank_by_prime":{p:q["joint_rank_lower_bound"] for p,q in by_field}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("rank",type=Path);p.add_argument("manifest",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    rank=a.rank.read_bytes()
    manifest=a.manifest.read_bytes()
    info=select(json.loads(rank),json.loads(manifest))
    info.update(rank_sha256=digest(rank),manifest_sha256=digest(manifest))
    with a.output.open("x") as out:
        json.dump(info,out,indent=2,sort_keys=True)
        out.write("\n")
    print(json.dumps(info,sort_keys=True))
