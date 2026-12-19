#!/usr/bin/env python3
"""Independent selected j8/84n sector repair and support audit."""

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
OUT=BASE/"theta12_j8_84n_sector_repair_independent_v1.json"
PRODUCER=BASE/"theta12_j8_84n_sector_repair_v1.json"
CANARY=BASE/"theta12_k8_84n_forward_selected_j8_canary_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value) if isinstance(value,list) else Fraction(value)


def rank(rows):
    pivots={}
    for row in rows:
        vector={i:value for i,value in enumerate(row) if value}
        while vector:
            pivot=min(vector)
            if pivot not in pivots:
                scale=vector[pivot]
                pivots[pivot]={i:value/scale for i,value in vector.items()}
                break
            factor=vector[pivot]
            for i,value in pivots[pivot].items():
                updated=vector.get(i,0)-factor*value
                if updated:
                    vector[i]=updated
                else:
                    vector.pop(i,None)
    return len(pivots)


def cells(query):
    return sum(len(rows) for by_key in query.values() for rows in by_key.values())


def main():
    assert not OUT.exists()
    producer=json.loads(PRODUCER.read_text())
    canary=json.loads(CANARY.read_text())
    assert producer["passed"] and canary["passed"]
    assert digest(PRODUCER)=="bff6f069be18e7110c99f08235ab081626700138a766fe0481066d0db14d2f06"
    assert [q(value) for value in canary["direct_forward_response"]]==[Fraction(143264),Fraction(0)]
    for relative,expected in producer["bindings"].items():
        assert digest(ROOT/relative)==expected
    pair_path=BASE/"theta11_pair_j3_16.json"
    pair=json.loads(pair_path.read_text())
    spinor,inverse=old.source_maps()
    targets=[]
    for pivot in pair["exterior_pivot_rows"]:
        radical=tuple(pivot["active"]);active=tuple(pivot["radical"])
        mask,phase=batch.pair.mapped_mask(radical,active,spinor)
        assert mask.bit_count()==11 and (mask&65535).bit_count()==8
        targets.append({"physical_mask":mask,"target_type":"16",
                        "w_covectors":((0,1),(2,-1))})
    assert len(targets)==12
    _,action=batch.probe.actions()
    pre=json.loads((BASE/"theta12_lift_preflight.json").read_text())
    paction={rho:(beta,sgn) for beta,rho,sgn in pre["momentum_active_spinor_entries"]}
    support={}
    for mode,degree in (("momentum",8),("d0",8),("d0",9)):
        support[f"{mode}_{degree}"]={}
        for typ,branch in (("36","36"),("84","84p"),("84","84n"),("126","126")):
            query=selected.query(targets,typ,branch,mode,degree,action,spinor,inverse,paction)
            support[f"{mode}_{degree}"][branch]=cells(query)
    assert support==producer["branch_preadjoint_coefficient_support"]
    assert support["momentum_8"]=={"36":0,"84p":0,"84n":54,"126":0}
    assert support["d0_8"]=={"36":0,"84p":0,"84n":238,"126":0}
    assert all(x==0 for x in support["d0_9"].values())
    momentum_query=selected.query(targets,"84","84n","momentum",8,action,spinor,inverse,paction)
    correction_query=selected.query(targets,"84","84n","d0",8,action,spinor,inverse,paction)
    leading_path=BASE/"theta10_source_highest_k8_84.json"
    correction_path=BASE/"theta12_source_highest_fast_k4_84.json"
    leading=json.loads(leading_path.read_text())["basis"]
    correction=json.loads(correction_path.read_text())["basis"]
    assert len(leading)==13 and len(correction)==32
    source_values=old.evaluate(momentum_query,"84",leading,12)
    correction_swapped=[[[active,radical,q(coefficient)] for radical,active,coefficient in vector]
                        for vector in correction]
    correction_values=old.evaluate(correction_query,"84",correction_swapped,12)
    corrected=[[value for row in col for value in row] for col in correction_values]
    assert all(len(col)==24 for col in corrected)
    relation=json.loads((BASE/"theta10_j0123_lift_relation_basis.json").read_text())
    labels=[tuple(x) for x in relation["source_labels"]]
    sources=[]
    for free in (37,38):
        weights=[Fraction(0)]*13
        for index,relative_weight in relation["fifty_joint_relations"][free]:
            if index<249:
                continue
            for source_index,source_weight in relation["p0_kernel_vectors"][index-249]:
                degree,typ,branch,copy=labels[source_index]
                if degree==8:
                    assert (typ,branch)==("84","84n")
                    weights[copy]+=q(relative_weight)*q(source_weight)
        row=[Fraction(0)]*24
        for copy,weight in enumerate(weights):
            for i,response_pair in enumerate(source_values[copy]):
                row[2*i]+=weight*response_pair[0]
                row[2*i+1]+=weight*response_pair[1]
        sources.append(row)
    assert sources==[[q(value) for value in col] for col in producer["source_responses"]]
    assert rank(corrected)==rank(corrected+sources)==12
    for source_col,sparse in zip(sources,producer["exact_correction_solution_sparse_rows"]):
        weights={copy:q(value) for copy,value in sparse}
        for row in range(24):
            assert source_col[row]+sum((weight*corrected[copy][row]
                                        for copy,weight in weights.items()),Fraction(0))==0
    assert producer["all_24_selected_real_imag_rows_cancelled_for_both"]
    exterior=json.loads((BASE/"theta11_target_highest_fast_j3_16.json").read_text())["basis"]
    keys=[(tuple(item["radical"]),tuple(item["active"])) for item in pair["exterior_pivot_rows"]]
    pivot_matrix=[]
    for vector in exterior:
        values={(tuple(r),tuple(a)):q(c) for r,a,c in vector}
        pivot_matrix.append([values.get(key,Fraction(0)) for key in keys])
    assert rank(pivot_matrix)==12
    report={"schema":"direct-theta12-j8-84n-sector-repair-independent-v1",
            "passed":True,"selected_masks":12,"real_imag_rows":24,
            "preadjoint_nonempty_cells":support,"correction_rank":12,
            "correction_plus_two_source_rank":12,"exterior_pivot_rank":12,
            "two_exact_backsolves_all_rows":True,
            "original_forward_physical_canary_sha256":digest(CANARY),
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in
                            (PRODUCER,CANARY,pair_path,leading_path,correction_path,
                             BASE/"theta10_j0123_lift_relation_basis.json",
                             BASE/"theta11_target_highest_fast_j3_16.json",batch.W,batch.PHASE,batch.probe.ACTIONS)},
            "scope":"Exact selected12-mask j8 W16 copy0-minus-copy2 sector audit. All four external branch preadjoint supports, 12 exterior pivots, 32 k8/84n correction columns, two fixed source rows, both exact 24-row backsolves and one original-forward physical cell are checked. This is selected necessary-sector repair only, not a complete first lift."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
