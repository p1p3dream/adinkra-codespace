#!/usr/bin/env python3
"""Couple omitted j6 rows to frozen selected j7+j8 exact responses."""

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


def rank_mod(columns,modulus):
    pivots={}
    for col in columns:
        vec=[(x.numerator%modulus)*pow(x.denominator%modulus,-1,modulus)%modulus
             for x in col]
        for pivot in sorted(pivots):
            factor=vec[pivot]
            if factor:
                row=pivots[pivot]
                vec=[(a-factor*b)%modulus for a,b in zip(vec,row)]
        while any(vec):
            pivot=next(i for i,x in enumerate(vec) if x)
            if pivot not in pivots:
                inv=pow(vec[pivot],-1,modulus)
                pivots[pivot]=[x*inv%modulus for x in vec]
                break
            factor=vec[pivot]
            vec=[(a-factor*b)%modulus for a,b in zip(vec,pivots[pivot])]
    return len(pivots)


def main():
    assert shutil.disk_usage(ROOT).free>15*2**30
    paths=[JOIN]
    def read(name):
        path=BASE/name;paths.append(path)
        value=json.loads(path.read_text());assert value["passed"],name
        return value
    frozen=read("theta12_j7_j8_fixed2_coupled_matrix_v2.json")
    frozen_receipt=read("theta12_j7_j8_fixed2_joint_exact_response_v2.json")
    assert digest(BASE/"theta12_j7_j8_fixed2_coupled_matrix_v2.json")==frozen_receipt["matrix_sha256"]
    fixed=read("theta12_j7_j8_fixed2_exact_backsolve_v1.json")
    backspill=read("theta12_j6_fixed2_backspill_v1.json")
    pre=read("theta12_lift_preflight.json")
    assert pre["theta12_source_by_radical_degree"][6]["84"]==51
    assert pre["theta12_source_by_radical_degree"][7]["36"]==34
    assert pre["theta12_source_by_radical_degree"][7]["126"]==55
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign
             in pre["momentum_active_spinor_entries"]}
    target=[]
    for typ,copies in (("16",(0,2)),("128",(1,))):
        pair=read(f"theta11_pair_j5_{typ}.json")
        for copy in copies:
            for item in pair["exterior_pivot_rows"]:
                radical=tuple(item["active"]);active=tuple(item["radical"])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                target.append({"physical_mask":mask,"physical_phase":list(phase),
                               "target_type":typ,"w_covectors":((copy,1),),
                               "radical":list(radical),"active":list(active)})
    assert len(target)==113
    response={};support={};checkpoints=[]
    for source_degree,branch,name in (
        (7,"36","theta12_source_highest_fast_k5_36.json"),
        (7,"126","theta12_source_highest_fast_k5_126.json"),
        (6,"84p","theta12_source_highest_fast_k6_84.json"),
        (6,"84n","theta12_source_highest_fast_k6_84.json"),
    ):
        external="84" if branch.startswith("84") else branch
        basis=read(name)["basis"]
        assert len(basis)==(34 if branch=="36" else 55 if branch=="126" else 51)
        q=projected.query(target,external,branch,"d0",source_degree,
                          inverse_action,spinor,inverse_spinor,paction)
        support[branch]=sum(len(rows) for by in q.values() for rows in by.values())
        formatted=[[[active,radical,joint.rational(c) if isinstance(c,list)
                     else Fraction(c)] for radical,active,c in vector]
                   for vector in basis]
        del basis
        response[branch]=[[value for row in col for value in row]
                          for col in old.evaluate(q,external,formatted,113)]
        checkpoint=BASE/f"theta12_j6_omitted_correction_{branch}_v1.json"
        checkpoint.write_text(json.dumps({
            "schema":"strict330-j6-omitted-correction-response-v1",
            "passed":True,"branch":branch,"source_degree":source_degree,
            "nonempty_query_cells":support[branch],
            "responses":[[[v.numerator,v.denominator] for v in col]
                         for col in response[branch]],
            "basis_sha256":digest(BASE/name),
        },sort_keys=True,separators=(",",":"))+"\n")
        checkpoints.append(checkpoint)
        print("BLOCK",branch,len(response[branch]),support[branch],
              digest(checkpoint),flush=True)
    frozen_corrections=[[Fraction(n,d) for n,d in col]
                        for col in frozen["nuisance_columns"]]
    frozen_sources=[[Fraction(n,d) for n,d in col]
                    for col in frozen["source_columns"]]
    assert len(frozen_corrections)==153 and len(frozen_sources)==2
    correction_j6=[]
    for branch in ("36","126"):
        correction_j6.extend(response[branch])
    correction_j6.extend([[Fraction(0)]*226 for _ in range(64)])
    assert len(correction_j6)==153
    prior=joint.parse_weights(BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.correction_null")
    null_columns=[]
    for _,vector in sorted(prior.items()):
        out=[Fraction(0)]*226
        for index,weight in vector.items():
            if 466<=index<517:base=response["84p"][index-466]
            elif 517<=index<568:base=response["84n"][index-517]
            else:continue
            for i,value in enumerate(base):out[i]+=weight*value
        null_columns.append(out)
    assert len(null_columns)==82
    residual=[]
    for row in backspill["nonzero_residuals"]:
        out=[Fraction(0)]*226
        for i,value in row:out[i]=Fraction(*value)
        residual.append(out)
    source_j6=[]
    for idx,sparse in enumerate(fixed["solution_sparse_rows"]):
        out=residual[idx].copy()
        for index,value in sparse:
            for i,response_value in enumerate(correction_j6[index]):
                out[i]-=Fraction(*value)*response_value
        source_j6.append(out)
    # Reconstruct the fixed backspill with the frozen solution coefficients.
    for idx,sparse in enumerate(fixed["solution_sparse_rows"]):
        assert all(source_j6[idx][i]+sum(Fraction(*weight)*correction_j6[j][i]
                          for j,weight in sparse)==residual[idx][i]
                   for i in range(226))
    nuisance=[j6+j78 for j6,j78 in zip(correction_j6,frozen_corrections)]
    nuisance += [j6+[Fraction(0)]*202 for j6 in null_columns]
    sources=[j6+j78 for j6,j78 in zip(source_j6,frozen_sources)]
    assert len(nuisance)==235 and all(len(v)==428 for v in nuisance+sources)
    matrix_path=BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json"
    matrix_path.write_text(json.dumps({
        "schema":"strict330-j6-j8-fixed2-joint-rational-matrix-v1",
        "passed":True,
        "nuisance_columns":[[[v.numerator,v.denominator] for v in col]
                            for col in nuisance],
        "source_columns":[[[v.numerator,v.denominator] for v in col]
                          for col in sources],
        "checkpoint_sha256":{str(p.relative_to(ROOT)):digest(p)
                             for p in checkpoints},
    },sort_keys=True,separators=(",",":"))+"\n")
    ranks={}
    for prime in (65521,65537,65539):
        ranks[str(prime)]=[rank_mod(nuisance,prime),
                           rank_mod(nuisance+sources[:1],prime),
                           rank_mod(nuisance+sources,prime)]
        print("RANK",prime,ranks[str(prime)],flush=True)
    report={
        "schema":"strict330-j6-j8-fixed2-joint-mod-v1",
        "passed":True,
        "scope":"Necessary 113 omitted j6 channels plus frozen 89 complementary j7 and 12 j8 channels, two displayed sources and 235 corrections including all 82 prior null variations. Modular rank triage only; selected earlier j6/j7 normalization and full target still require separate exact join.",
        "target_real_imag_rows":428,
        "nuisance_columns":235,
        "source_labels":[37,38],
        "branch_nonempty_query_cells":support,
        "modular_ranks":ranks,
        "matrix_sha256":digest(matrix_path),
        "checkpoint_sha256":{str(p.relative_to(ROOT)):digest(p)
                             for p in checkpoints},
        "bindings":{str(p.relative_to(ROOT)):digest(p)
                    for p in dict.fromkeys(paths+[BASE/"theta12_full_j5_exact_source_kernel_v3.tsv.correction_null",
                                                 batch.W,batch.PHASE,Path(__file__)])},
    }
    output=BASE/"theta12_j6_j8_fixed2_joint_mod_v1.json"
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),"ranks":ranks}))


if __name__=="__main__":main()
