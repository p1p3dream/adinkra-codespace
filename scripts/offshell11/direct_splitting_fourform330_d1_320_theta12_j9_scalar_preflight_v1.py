#!/usr/bin/env python3
"""Bound next j7-scalar target grade by character and preadjoint support."""

from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as projected
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
SCRIPT=ROOT/"scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_j8_whole38_mod_v1.py"
SPEC=importlib.util.spec_from_file_location("whole",SCRIPT)
whole=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(whole)


def digest(path):return sha256(path.read_bytes()).hexdigest()


def main():
    paths=[SCRIPT]
    def read(name):
        path=BASE/name;paths.append(path)
        x=json.loads(path.read_text());assert x["passed"],name
        return x
    pre=read("theta12_lift_preflight.json")
    lower=read("theta12_j6_j8_fixed2_joint_matrix_v1.json")
    upper=read("theta12_j6_j8_whole38_joint_matrix_v1.json")
    kernel=read("theta12_j6_j7_full42_kernel_basis_v1.json")
    scalar=read("theta12_full_j5_exact_survivor_scalar_v1.json")
    assert digest(BASE/"theta12_j6_j8_fixed2_joint_matrix_v1.json")==upper["nuisance_matrix_sha256"]
    nuisance=[[Fraction(n,d) for n,d in col]
              for col in lower["nuisance_columns"]]
    sources=[[Fraction(n,d) for n,d in col]
             for col in upper["source_columns"]]
    assert len(sources)==38
    scalar_rows=[]
    for vector in kernel["source_free_kernel_sparse_vectors"]:
        row=[sum(Fraction(*value)*Fraction(*scalar["scalar_rows"][grade][i-133])
                 for i,value in vector if i>=133)
             for grade in (22,23,24,25)]
        scalar_rows.append(row)
    assert len(scalar_rows)==38
    assert all(not row[1] and not row[3] for row in scalar_rows)
    ranks={}
    for prime in (65521,65537,65539):
        base=whole.modrank(nuisance+sources,prime)
        rank7=whole.modrank([col+[Fraction(0)] for col in nuisance]
                            +[col+[row[0]] for col,row in zip(sources,scalar_rows)],prime)
        rank78=whole.modrank([col+[Fraction(0)]*2 for col in nuisance]
                             +[col+[row[0],row[2]]
                               for col,row in zip(sources,scalar_rows)],prime)
        ranks[str(prime)]={"base":base,"plus_j7_scalar":rank7,
                           "plus_j7_j8_scalar":rank78}
    assert all(row=={"base":194,"plus_j7_scalar":195,
                     "plus_j7_j8_scalar":196} for row in ranks.values())
    spinor,inverse_spinor=old.source_maps()
    _,inverse_action=batch.probe.actions()
    paction={rho:(beta,sign) for beta,rho,sign
             in pre["momentum_active_spinor_entries"]}
    support={}
    for typ,copies in (("16",range(4)),("128",range(2))):
        pair=read(f"theta11_pair_j2_{typ}.json")
        for copy in copies:
            target=[]
            for p in pair["exterior_pivot_rows"]:
                radical=tuple(p["active"]);active=tuple(p["radical"])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                target.append({"physical_mask":mask,"physical_phase":list(phase),
                               "target_type":typ,"w_covectors":((copy,1),),
                               "radical":list(radical),"active":list(active)})
            cell={}
            for mode,degree in (("momentum",9),("d0",9),("d0",10)):
                for external,branch in (("36","36"),("84","84p"),
                                        ("84","84n"),("126","126")):
                    q=projected.query(target,external,branch,mode,degree,
                                      inverse_action,spinor,inverse_spinor,paction)
                    cell[f"{mode}/{degree}/{branch}"]=sum(len(rows) for by in q.values()
                                                          for rows in by.values())
            support[f"{typ}/{copy}"]=cell
    result={
        "schema":"strict330-theta12-j9-j7-scalar-preflight-v1",
        "passed":True,
        "scope":"Character and preadjoint support only. The prior selected j6+j7+j8 necessary kernel has modular j7 scalar rank1 and j7+j8 rank2; no higher-target correction quotient or regular lift is established.",
        "prior_selected_rank_mod":ranks,
        "j9_target_character":pre["theta11_target_by_radical_degree"][9],
        "k9_correction_character":pre["theta12_source_by_radical_degree"][9],
        "k10_correction_character":pre["theta12_source_by_radical_degree"][10],
        "j9_nonempty_preadjoint_coefficient_cells":support,
        "complement_reuse":"Exterior signed factor swap relates theta11 j9 to archived j2, theta12 k9 to archived k3 and k10 to archived k2; physical derivative action still requires explicit variance/Hodge audit.",
        "bindings":{str(p.relative_to(ROOT)):digest(p)
                    for p in dict.fromkeys(paths+[batch.W,batch.PHASE,Path(__file__)])},
    }
    output=BASE/"theta12_j9_j7scalar_preflight_v1.json"
    output.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),
                      "prior_selected_ranks":ranks,
                      "j9_target":result["j9_target_character"],
                      "k9_corrections":result["k9_correction_character"],
                      "k10_corrections":result["k10_correction_character"]}))


if __name__=="__main__":main()
