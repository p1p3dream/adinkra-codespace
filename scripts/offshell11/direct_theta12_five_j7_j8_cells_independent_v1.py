#!/usr/bin/env python3
"""Independent compact j7/j8 displayed-correction residual cells."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as selected
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_five_j7_j8_cells_independent_v1.json"


def digest(path):return sha256(path.read_bytes()).hexdigest()
def read(name):return json.loads((BASE/name).read_text())
def q(value):return Fraction(*value) if isinstance(value,list) else Fraction(value)


def all_targets(grade,spinor):
    rows=[]
    for typ,copies in (("16",4),("128",2)):
        pivots=read(f"theta11_pair_j{11-grade}_{typ}.json")["exterior_pivot_rows"]
        for copy in range(copies):
            for pivot in pivots:
                radical=tuple(pivot["active"]);active=tuple(pivot["radical"])
                mask,phase=batch.pair.mapped_mask(radical,active,spinor)
                rows.append({"target_type":typ,"w_covectors":((copy,1),),
                             "physical_mask":mask,"physical_phase":phase,
                             "radical":radical,"active":active})
    assert len(rows)=={7:178,8:116}[grade]
    return rows


def source_weights(relation,free):
    values=defaultdict(Fraction)
    for index,outer in relation["fifty_joint_relations"][free]:
        if index<249:continue
        for source_index,inner in relation["p0_kernel_vectors"][index-249]:
            values[tuple(relation["source_labels"][source_index])]+=q(outer)*q(inner)
    return {key:value for key,value in values.items() if value}


def main():
    assert not OUT.exists()
    receipt_path=BASE/"theta12_five_full_j7_j8_v1.json"
    receipt=read(receipt_path.name)
    assert receipt["passed"] and digest(receipt_path)=="48512992fbd0fc7f2efff55a2f43b89a7719f81abe7aec5d88d7982231f07df6"
    for relative,expected in receipt["bindings"].items():assert digest(ROOT/relative)==expected
    relation=read("theta10_j0123_lift_relation_basis.json")
    exact=read("theta12_j9_six_exact_gate_v1.json")
    coupled=read("theta12_j8_j9_j10_six_coupled_mod_v1.json")
    correction_labels=[tuple(x) for x in coupled["highgrade_source_labels"]]
    correction={free:{correction_labels[index]:q(value) for index,value in sparse}
                for free,sparse in zip(range(44,49),exact["five_backsolve_correction_weights"])}
    spinor,inverse=old.source_maps()
    _,action=batch.probe.actions()
    pre=read("theta12_lift_preflight.json")
    paction={rho:(beta,sign) for beta,rho,sign in pre["momentum_active_spinor_entries"]}
    tests=((7,44,1),(8,44,12),(8,47,0))
    results=[]
    for grade,free,row_index in tests:
        target=all_targets(grade,spinor)[row_index]
        source=source_weights(relation,free)
        terms=defaultdict(dict)
        for (degree,typ,branch,copy),weight in source.items():
            if degree==grade:terms[("momentum",typ,branch,degree)][copy]=weight
        if grade==8:
            for (degree,typ,branch,copy),weight in correction[free].items():
                assert degree==9
                terms[("d0",typ,branch,degree)][copy]=weight
        subtotal={};total=[Fraction(0),Fraction(0)]
        for (mode,typ,branch,degree),copy_weights in sorted(terms.items()):
            query=selected.query([target],typ,branch,mode,degree,
                                 action,spinor,inverse,paction)
            if mode=="momentum":
                basis=read(f"theta10_source_highest_k{degree}_{typ}.json")["basis"]
            else:
                original=read(f"theta12_source_highest_fast_k3_{typ}.json")["basis"]
                basis=[[[active,radical,[-q(value).numerator,q(value).denominator]]
                        for radical,active,value in vector] for vector in original]
            values=old.evaluate(query,typ,basis,1)
            cell=[sum((weight*values[copy][0][axis] for copy,weight in copy_weights.items()),
                      Fraction(0)) for axis in (0,1)]
            total=[x+y for x,y in zip(total,cell)]
            subtotal[f"{mode}/{typ}/{branch}"]=[str(x) for x in cell]
        expected={index:(q(real),q(imag)) for index,real,imag in
                  receipt["responses"][str(grade)]["nonzero_by_free"][str(free)]}
        assert tuple(total)==expected[row_index]
        results.append({"grade":grade,"free_label":free,"target_complex_row":row_index,
                        "target":target,"contributions":subtotal,
                        "response":[str(x) for x in total]})
    report={"schema":"direct-theta12-five-j7-j8-cells-independent-v1","passed":True,
            "tests":results,"exact_responses_match":True,
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (receipt_path,BASE/"theta10_j0123_lift_relation_basis.json",
                             BASE/"theta12_j9_six_exact_gate_v1.json",
                             BASE/"theta12_j8_j9_j10_six_coupled_mod_v1.json",
                             BASE/"theta11_pair_j4_16.json",
                             BASE/"theta11_pair_j3_16.json",batch.W,batch.PHASE)},
            "scope":"Three independent representative invariant j7/j8 physical-coordinate residual cells for five displayed j9 correction solutions. Other rows, alternative corrections and complete first lift remain open."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":main()
