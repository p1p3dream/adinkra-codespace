#!/usr/bin/env python3
"""Stream the one missing degree-six source branch, then join all 38 sources."""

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
SPEC=importlib.util.spec_from_file_location("joint",JOIN)
joint=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(joint)


def digest(path):return sha256(path.read_bytes()).hexdigest()


def q(value):return Fraction(*value) if isinstance(value,list) else Fraction(value)


def modrank(columns,prime):
    pivots={}
    for column in columns:
        values=[v.numerator*pow(v.denominator,-1,prime)%prime for v in column]
        for pivot in sorted(pivots):
            factor=values[pivot]
            if factor:
                values=[(a-factor*b)%prime for a,b in zip(values,pivots[pivot])]
        while any(values):
            pivot=next(i for i,v in enumerate(values) if v)
            if pivot not in pivots:
                inv=pow(values[pivot],-1,prime)
                pivots[pivot]=[v*inv%prime for v in values]
                break
            factor=values[pivot]
            values=[(a-factor*b)%prime for a,b in zip(values,pivots[pivot])]
    return len(pivots)


def main():
    assert shutil.disk_usage(ROOT).free>15*2**30
    paths=[JOIN]
    def read(name):
        path=BASE/name;paths.append(path)
        x=json.loads(path.read_text());assert x["passed"],name
        return x
    source_basis_path=BASE/"theta10_source_highest_k6_84.json"
    source_basis_sha=digest(source_basis_path)
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    pre=read("theta12_lift_preflight.json")
    paction={rho:(beta,sign) for beta,rho,sign
             in pre["momentum_active_spinor_entries"]}
    targets=[]
    for typ,copies in (("16",(0,2)),("128",(1,))):
        pair=read(f"theta11_pair_j5_{typ}.json")
        for copy in copies:
            for item in pair["exterior_pivot_rows"]:
                radical=tuple(item["active"]);active=tuple(item["radical"])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                targets.append({"physical_mask":mask,"physical_phase":list(phase),
                                "target_type":typ,"w_covectors":((copy,1),),
                                "radical":list(radical),"active":list(active)})
    assert len(targets)==113
    basis=read("theta10_source_highest_k6_84.json")["basis"]
    assert len(basis)==32
    source6={};support={};checkpoints=[]
    for branch in ("84p","84n"):
        query=projected.query(targets,"84",branch,"momentum",6,
                              inverse_action,spinor,inverse_spinor,paction)
        support[branch]=sum(len(rows) for by in query.values()
                            for rows in by.values())
        source6[branch]=[[v for row in column for v in row]
                         for column in old.evaluate(query,"84",basis,113)]
        checkpoint=BASE/f"theta12_j6_omitted_source_{branch}_v1.json"
        checkpoint.write_text(json.dumps({
            "schema":"strict330-j6-omitted-source-response-v1",
            "passed":True,"branch":branch,"source_degree":6,
            "nonempty_query_cells":support[branch],
            "responses":[[[v.numerator,v.denominator] for v in col]
                         for col in source6[branch]],
            "basis_sha256":source_basis_sha,
        },sort_keys=True,separators=(",",":"))+"\n")
        checkpoints.append(checkpoint)
        print("SOURCE BLOCK",branch,support[branch],digest(checkpoint),flush=True)
    del basis
    correction6={branch:[[q(v) for v in col] for col in
                         read(f"theta12_j6_omitted_correction_{branch}_v1.json")
                         ["responses"]] for branch in ("84p","84n")}
    checkpoint={key:[[q(v) for v in col] for col in
                    read(f"theta12_j7_j8_fixed2_block_{key}_v2.json")
                    ["responses"]]
                for key in ("momentum_7_36_j7","momentum_7_126_j7",
                            "momentum_8_84n_j8")}
    frozen=read("theta12_j6_j8_fixed2_joint_matrix_v1.json")
    frozen_receipt=read("theta12_j6_j8_fixed2_joint_mod_v1.json")
    assert digest(BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json")==frozen_receipt["matrix_sha256"]
    nuisance=[[q(v) for v in col] for col in frozen["nuisance_columns"]]
    assert len(nuisance)==235
    relation=read("theta10_j0123_lift_relation_basis.json")
    labels=[tuple(x) for x in relation["source_labels"]]
    scalar=read("theta12_full_j5_exact_survivor_scalar_v1.json")
    particular=joint.parse_weights(BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.corrections")
    kernel=read("theta12_j6_j7_full42_kernel_basis_v1.json")
    assert kernel["source_free_kernel_dimension"]==38
    frees=scalar["source_kernel_free_relation_indices"]
    assert len(frees)==42
    # Each of the 42 prior source representatives includes its fixed
    # correction from the exact j<=5 solve.
    base_source=[]
    for free in frees:
        result=[Fraction(0)]*428
        for index,weight in relation["fifty_joint_relations"][free]:
            if index<249:continue
            for source_index,source_weight in relation["p0_kernel_vectors"][index-249]:
                degree,typ,branch,copy=labels[source_index]
                if degree==6 and branch in source6:
                    data=source6[branch][copy];offset=0
                elif degree==7 and branch in ("36","126"):
                    data=checkpoint[f"momentum_7_{branch}_j7"][copy];offset=226
                elif degree==8 and branch=="84n":
                    data=checkpoint["momentum_8_84n_j8"][copy];offset=404
                else:continue
                factor=q(weight)*q(source_weight)
                if factor:
                    for i,v in enumerate(data):result[offset+i]+=factor*v
        for index,weight in particular[free].items():
            if 466<=index<517:branch,copy="84p",index-466
            elif 517<=index<568:branch,copy="84n",index-517
            else:continue
            data=correction6[branch][copy]
            for i,v in enumerate(data):result[i]+=weight*v
        base_source.append(result)
    assert len(base_source)==42
    source38=[];scalar38=[]
    scalar_rows=[[q(value) for value in scalar["scalar_rows"][row]]
                 for row in (18,19,20,21)]
    for vector in kernel["source_free_kernel_sparse_vectors"]:
        physical=[Fraction(0)]*428
        scalars=[Fraction(0)]*4
        for index,value in vector:
            if index<133:continue  # Its nuisance adjustment is in M's image.
            source_index=index-133;weight=q(value)
            for i,v in enumerate(base_source[source_index]):physical[i]+=weight*v
            for i,row in enumerate(scalar_rows):scalars[i]+=weight*row[source_index]
        source38.append(physical);scalar38.append(scalars)
    assert len(source38)==len(scalar38)==38
    fixed=[[q(v) for v in col] for col in frozen["source_columns"]]
    for free,expected in ((37,fixed[0]),(38,fixed[1])):
        index=kernel["source_free_kernel_labels"].index(free)
        assert source38[index]==expected
    matrix_path=BASE/"theta12_j6_j8_whole38_joint_matrix_v1.json"
    matrix_path.write_text(json.dumps({
        "schema":"strict330-j6-j8-whole38-rational-matrix-v1",
        "passed":True,
        "nuisance_matrix_sha256":digest(BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json"),
        "source_labels":kernel["source_free_kernel_labels"],
        "source_columns":[[[v.numerator,v.denominator] for v in col]
                          for col in source38],
        "j6_scalar_rows":[[[v.numerator,v.denominator] for v in col]
                          for col in scalar38],
        "checkpoint_sha256":{str(path.relative_to(ROOT)):digest(path)
                             for path in checkpoints},
    },sort_keys=True,separators=(",",":"))+"\n")
    # Rank of L restricted to the joint source/correction kernel is the
    # row-rank increment when the scalar rows are appended to M.
    ranks={}
    for prime in (65521,65537,65539):
        base=modrank(nuisance,prime)
        joined=modrank(nuisance+source38,prime)
        augmented=[col+[Fraction(0)]*4 for col in nuisance]
        augmented += [col+scal for col,scal in zip(source38,scalar38)]
        scalar_rank=modrank(augmented,prime)
        ranks[str(prime)]={"nuisance":base,"joined":joined,
                           "scalar_augmented":scalar_rank,
                           "compatible_source_dimension":38-(joined-base),
                           "j6_scalar_rank_on_compatible_kernel":scalar_rank-joined}
        print("RANK",prime,ranks[str(prime)],flush=True)
    out={
        "schema":"strict330-j6-j8-whole38-joint-mod-v1",
        "passed":True,
        "scope":"Complete 38 source directions of the prior selected j6+j7 necessary kernel tested on 428 selected j6+j7+j8 real/imag rows against 235 correction columns. Modular triage only, not a characteristic-zero lift or a complete target gate.",
        "source_branches_nonempty_query_cells":support,
        "source_columns":38,"nuisance_columns":235,"target_rows":428,
        "modular_ranks":ranks,
        "matrix_sha256":digest(matrix_path),
        "bindings":{str(path.relative_to(ROOT)):digest(path)
                    for path in dict.fromkeys(paths+[source_basis_path,
                        BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.corrections",
                        batch.W,batch.PHASE,Path(__file__)])},
    }
    output=BASE/"theta12_j6_j8_whole38_joint_mod_v1.json"
    output.write_text(json.dumps(out,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),"ranks":ranks}))


if __name__=="__main__":main()
