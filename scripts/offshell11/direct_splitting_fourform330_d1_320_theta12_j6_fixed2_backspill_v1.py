#!/usr/bin/env python3
"""Test lower j6 spill of two selected j7+j8 exact correction solutions."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import shutil
import sys

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as projected
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
JOIN=ROOT/"scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_j7_fixed2_joint_exact_v1.py"
spec=importlib.util.spec_from_file_location("joint",JOIN)
joint=importlib.util.module_from_spec(spec);spec.loader.exec_module(joint)


def digest(path):return sha256(path.read_bytes()).hexdigest()


def combine(basis,weights,correction=False):
    out=defaultdict(Fraction)
    for copy,weight in weights.items():
        if not weight:continue
        for first,second,value in basis[copy]:
            if correction:first,second=second,first
            value=joint.rational(value) if isinstance(value,list) else Fraction(value)
            out[(tuple(first),tuple(second))]+=weight*value
    return [[list(a),list(r),c] for (a,r),c in sorted(out.items()) if c]


def main():
    assert shutil.disk_usage(ROOT).free>15*2**30
    paths=[JOIN]
    def read(name):
        path=BASE/name;paths.append(path)
        value=json.loads(path.read_text());assert value["passed"],name
        return value
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    pre=read("theta12_lift_preflight.json")
    paction={rho:(beta,sign) for beta,rho,sign
             in pre["momentum_active_spinor_entries"]}
    target=[]
    for typ,copies in (("16",(0,2)),("128",(1,))):
        pivot=read(f"theta11_pair_j5_{typ}.json")
        for copy in copies:
            for p in pivot["exterior_pivot_rows"]:
                radical=tuple(p["active"]);active=tuple(p["radical"])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                target.append({"physical_mask":mask,"physical_phase":list(phase),
                               "target_type":typ,"w_covectors":((copy,1),),
                               "radical":list(radical),"active":list(active)})
    assert len(target)==113
    relation=read("theta10_j0123_lift_relation_basis.json")
    labels=[tuple(x) for x in relation["source_labels"]]
    solutions=read("theta12_j7_j8_fixed2_exact_backsolve_v1.json")
    weights={}
    for free in (37,38):
        row=defaultdict(Fraction)
        for index,rw in relation["fifty_joint_relations"][free]:
            if index<249:continue
            for si,sw in relation["p0_kernel_vectors"][index-249]:
                degree,typ,branch,copy=labels[si]
                if degree==6:
                    assert (typ,branch)==("84","84p")
                    row[copy]+=joint.rational(rw)*joint.rational(sw)
        weights[free]=row
    correction_weights={}
    for free,sparse in zip((37,38),solutions["solution_sparse_rows"]):
        assert all(not (89<=index<121) for index,value in sparse)
        correction_weights[free]={
            branch:{index-offset:Fraction(*value)
                    for index,value in sparse if start<=index<stop}
            for branch,start,stop,offset in (("36",0,34,0),
                                             ("126",34,89,34))}
    residuals=[[Fraction(0)]*(2*len(target)) for _ in range(2)]
    support={};combined_support={}
    for mode,degree,typ,branch,name,branch_weights,correction in (
        ("momentum",6,"84","84p","theta10_source_highest_k6_84.json",weights,False),
        ("d0",7,"36","36","theta12_source_highest_fast_k5_36.json",
         {free:correction_weights[free]["36"] for free in (37,38)},True),
        ("d0",7,"126","126","theta12_source_highest_fast_k5_126.json",
         {free:correction_weights[free]["126"] for free in (37,38)},True),
    ):
        q=projected.query(target,typ,branch,mode,degree,
                          inverse_action,spinor,inverse_spinor,paction)
        support[f"{mode}/{degree}/{branch}"]=sum(len(rows) for by in q.values()
                                                for rows in by.values())
        basis=read(name)["basis"]
        assert len(basis)==(32 if typ=="84" else 34 if typ=="36" else 55)
        vectors=[combine(basis,branch_weights[free],correction)
                 for free in (37,38)]
        del basis
        combined_support[f"{mode}/{degree}/{branch}"]=[len(v) for v in vectors]
        response=old.evaluate(q,typ,vectors,len(target))
        for source_index,column in enumerate(response):
            for i,row in enumerate(column):
                residuals[source_index][2*i]+=row[0]
                residuals[source_index][2*i+1]+=row[1]
        print("BLOCK",mode,degree,branch,"query",support[f"{mode}/{degree}/{branch}"],
              "combined",combined_support[f"{mode}/{degree}/{branch}"],flush=True)
    nonzero=[[(i,[value.numerator,value.denominator])
              for i,value in enumerate(row) if value] for row in residuals]
    out={
        "schema":"strict330-theta12-j6-fixed2-backspill-v1",
        "passed":True,
        "scope":"Exact residual of the two displayed j7+j8 correction solutions on 113 omitted j6 invariant target channels. Nonzero excludes only those fixed correction choices, not alternative corrections or source combinations.",
        "source_labels":[37,38],
        "target_complex_channels":113,
        "support":support,
        "combined_highest_support":combined_support,
        "nonzero_residuals":nonzero,
        "nonzero_counts":[len(v) for v in nonzero],
        "bindings":{str(p.relative_to(ROOT)):digest(p)
                    for p in dict.fromkeys(paths+[batch.W,batch.PHASE,Path(__file__)])},
    }
    path=BASE/"theta12_j6_fixed2_backspill_v1.json"
    path.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(path.relative_to(ROOT)),
                      "sha256":digest(path),
                      "nonzero_counts":out["nonzero_counts"],
                      "first_nonzero":[v[:3] for v in nonzero]}))


if __name__=="__main__":main()
