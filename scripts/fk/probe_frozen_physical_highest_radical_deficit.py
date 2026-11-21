#!/usr/bin/env python3
"""Exact formal and first-Clifford ranks on the degree-13 physical head."""

import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns
from solve_descendant_prolongations import add, echelon, kernel_maps
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_lowest_frame_hook import hook_rows, replay
from verify_frozen_physical_A3_socle_head import gamma_word


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    geo=a.results/"physical-dual-typed-first-local-gauge-20261119"
    mt=a.results/"physical-fk-pure-primitive-source-20261119"
    paths={"hooks":geo/"hook-full-operands.bin",
           "lowest":geo/"null-lowest-frame-hook-20261119.json",
           "clifford":mt/"null-clifford-section-complete-fixture.json",
           "geometry":mt/"null-metric-clifford-fixture.json"}
    prev=json.loads(paths["lowest"].read_bytes())
    cl=json.loads(paths["clifford"].read_bytes())
    mf=json.loads(paths["geometry"].read_bytes())
    assert prev["input_sha256"]["hook_operands"]==sha(paths["hooks"])
    assert prev["input_sha256"]["null_derivatives"]==sha(paths["clifford"])
    low=prev["lowest_frame_basis_ordinals"]
    replay(hook_rows(paths["hooks"],low)[0],prev["isolated_derivatives"],low)
    high=[i for i in range(32) if i not in low]
    g=cl["gamma_columns"]
    assert all(gamma_word(g,(0,1),s)==(s,-1) for s in high)
    hlabels=[tuple(z) for z in mf["h_component_labels"]]
    for s,metric in enumerate(exact_raw_metric_columns(cl,mf)):
        if s not in high:
            continue
        for d in range(16):
            vals={hlabels[j]:v for (k,j),v in metric.items() if k==d}
            assert not vals or vals.keys()=={(0,0),(0,1),(1,1)}
            assert len(set(vals.values()))<=1
    rows,nx=hook_rows(paths["hooks"],high)
    for row in rows:
        assert len({k//16^high[k%16] for k in row})<=1
    piv=echelon(rows)
    f,maps=kernel_maps(piv,256)
    tags={k:k//16^high[k%16] for k in f}
    results=[]
    for tag in high:
        eqs=[]
        for d,e in combinations_with_replacement(range(16),2):
            for j,s in enumerate(high):
                if d^e^s!=tag:
                    continue
                r={}
                for b,c in ((d,e),(e,d)):
                    for k,v in maps[16*c+j].items():
                        assert tags[k]^b==tag
                        add(r,k,v)
                if d==e:
                    assert s==tag
                    add(r,256,-2)
                if r:
                    eqs.append(r)
        p=echelon(eqs)
        z,k=kernel_maps(p,257)
        assert all(not sum(v*k[i].get(j,0) for i,v in r.items())
                   for r in eqs for j in set().union(*(k[i].keys() for i in r)))
        results.append({"raw_spinor":tag,"rank":len(p),"equations":len(eqs),
                        "permits_nonzero_projected_frame":bool(k[256])})
    out={"schema":"11d-frozen-physical-high-radical-deficit-pilot-v1",
         "input_sha256":{k:sha(p) for k,p in paths.items()},
         "external_H_boost_weight":3,"source_radical_degree":13,
         "metric_curvature_vanishes_on_entire_heads":True,
         "formal_hook_ranks":{"X2":len(echelon(rows[:nx])),"both":len(piv)},
         "formal_hook_register_nullity":len(f),
         "first_Clifford_projected_frame_dimension":sum(x["permits_nonzero_projected_frame"] for x in results),
         "blocks":results,
         "scope":"Leading degree-13 head only. First Clifford compatibility is necessary; a surviving projected head is not a full field or a lift."}
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print({k:v for k,v in out.items() if k not in ("blocks","input_sha256")})


if __name__=="__main__":
    main()
