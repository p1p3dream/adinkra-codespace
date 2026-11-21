#!/usr/bin/env python3
"""Exact k8/84n correction on the full relevant j8 invariant sector."""

from fractions import Fraction
from hashlib import sha256
import importlib.util
import json
from pathlib import Path
import shutil
import sys


ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as projected
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
JOIN=ROOT/"scripts/offshell11/direct_splitting_fourform330_d1_320_theta12_j6_j7_fixed2_joint_exact_v1.py"
spec=importlib.util.spec_from_file_location("joint",JOIN)
joint=importlib.util.module_from_spec(spec);spec.loader.exec_module(joint)
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"


def digest(path):return sha256(path.read_bytes()).hexdigest()


def solve_correction(columns, target):
    rows=[[column[i] for column in columns]+[-target[i]]
          for i in range(len(target))]
    pivots=[]
    current=0
    width=len(columns)
    for col in range(width):
        candidate=next((i for i in range(current,len(rows))
                        if rows[i][col]),None)
        if candidate is None:continue
        rows[current],rows[candidate]=rows[candidate],rows[current]
        head=rows[current][col]
        for j in range(col,width+1):rows[current][j]/=head
        for i in range(len(rows)):
            if i==current:continue
            factor=rows[i][col]
            if factor:
                for j in range(col,width+1):rows[i][j]-=factor*rows[current][j]
        pivots.append(col)
        current+=1
        if current==len(rows):break
    assert all(not row[-1] for row in rows[current:])
    answer=[Fraction(0)]*width
    for i,pivot in enumerate(pivots):answer[pivot]=rows[i][-1]
    assert all(sum(answer[j]*column[i] for j,column in enumerate(columns)
                   if answer[j])==-target[i] for i in range(len(target)))
    return answer


def main():
    free=shutil.disk_usage(ROOT).free
    if free<15*2**30:raise RuntimeError("disk free below 15 GiB")
    pair_path=BASE/"theta11_pair_j3_16.json"
    source_path=BASE/"theta10_source_highest_k8_84.json"
    correction_path=BASE/"theta12_source_highest_fast_k4_84.json"
    relation_path=BASE/"theta10_j0123_lift_relation_basis.json"
    scalar_path=BASE/"theta12_full_j5_exact_survivor_scalar_v1.json"
    preflight_path=BASE/"theta12_lift_preflight.json"
    kernel_path=BASE/"theta12_j6_j7_full42_kernel_basis_v1.json"
    spinor,inverse_spinor=old.source_maps()
    pivots=json.loads(pair_path.read_text())["exterior_pivot_rows"]
    targets=[]
    for pivot in pivots:
        radical=tuple(pivot["active"])
        active=tuple(pivot["radical"])
        mask,phase=batch.pair.mapped_mask(radical,active,spinor)
        assert mask.bit_count()==11 and (mask&65535).bit_count()==8
        targets.append({"physical_mask":mask,"physical_phase":list(phase),
                        "target_type":"16","w_covectors":((0,1),(2,-1)),
                        "radical":list(radical),"active":list(active)})
    assert len(targets)==12
    _,inverse_action=batch.probe.actions()
    pre=json.loads(preflight_path.read_text())
    paction={rho:(beta,sign) for beta,rho,sign
             in pre["momentum_active_spinor_entries"]}
    support={}
    for mode,degree in (("momentum",8),("d0",8),("d0",9)):
        row={}
        for typ,branch in (("36","36"),("84","84p"),
                           ("84","84n"),("126","126")):
            query=projected.query(targets,typ,branch,mode,degree,
                                  inverse_action,spinor,inverse_spinor,paction)
            row[branch]=sum(len(entries) for by in query.values()
                            for entries in by.values())
        support[f"{mode}_{degree}"]=row
    assert support["momentum_8"]=={"36":0,"84p":0,"84n":54,"126":0}
    assert support["d0_8"]=={"36":0,"84p":0,"84n":238,"126":0}
    assert support["d0_9"]=={"36":0,"84p":0,"84n":0,"126":0}
    qsource=projected.query(targets,"84","84n","momentum",8,
                            inverse_action,spinor,inverse_spinor,paction)
    qcorrection=projected.query(targets,"84","84n","d0",8,
                                inverse_action,spinor,inverse_spinor,paction)
    source=json.loads(source_path.read_text())
    correction=json.loads(correction_path.read_text())
    assert source["passed"] and correction["passed"]
    assert len(source["basis"])==13 and len(correction["basis"])==32
    source_values=old.evaluate(qsource,"84",source["basis"],len(targets))
    correction_basis=[[[active,radical,
                        joint.rational(value) if isinstance(value,list)
                        else Fraction(value)]
                       for radical,active,value in vector]
                      for vector in correction["basis"]]
    correction_values=old.evaluate(qcorrection,"84",correction_basis,len(targets))
    relations=json.loads(relation_path.read_text())
    labels=[tuple(value) for value in relations["source_labels"]]
    free_labels=(37,38)
    source_columns=[]
    for free_label in free_labels:
        weights=[Fraction(0)]*13
        for index,relation_weight in relations["fifty_joint_relations"][free_label]:
            if index<249:continue
            for source_index,source_weight in relations["p0_kernel_vectors"][index-249]:
                degree,typ,branch,copy=labels[source_index]
                if degree==8:
                    assert (typ,branch)==("84","84n")
                    weights[copy]+=joint.rational(relation_weight)*joint.rational(source_weight)
        result=[Fraction(0)]*24
        for copy,weight in enumerate(weights):
            for i,row in enumerate(source_values[copy]):
                result[2*i]+=weight*row[0]
                result[2*i+1]+=weight*row[1]
        source_columns.append(result)
    correction_columns=[[value for row in column for value in row]
                        for column in correction_values]
    correction_rank=joint.rank(correction_columns)
    augmented_rank=joint.rank(correction_columns+source_columns)
    assert correction_rank==augmented_rank==12
    solutions=[solve_correction(correction_columns,source)
               for source in source_columns]
    # All physical W320 highest covectors are tested on the complete exterior
    # pivot sets, not just the chosen W16 copy0-minus-copy2 slice.
    full_pivots={typ:json.loads((BASE/f"theta11_pair_j3_{typ}.json").read_text())
                 ["exterior_pivot_rows"] for typ in ("16","128")}
    full_targets={}
    for typ,pivot_rows in full_pivots.items():
        full_targets[typ]=[]
        for pivot in pivot_rows:
            radical=tuple(pivot["active"])
            active=tuple(pivot["radical"])
            mask,_=batch.pair.mapped_mask(radical,active,spinor)
            full_targets[typ].append({"physical_mask":mask,"target_type":typ})
    def flattened(query):
        return {(ext,key,row):value for ext,by in query.items()
                for key,rows in by.items() for row,value in rows.items()}
    covector_support={}
    for mode in ("momentum","d0"):
        row={}
        for typ,copies in (("16",4),("128",2)):
            values=[]
            for copy in range(copies):
                test=[dict(item,w_covectors=((copy,1),))
                      for item in full_targets[typ]]
                query=projected.query(test,"84","84n",mode,8,
                                      inverse_action,spinor,inverse_spinor,paction)
                values.append(flattened(query))
            row[typ]=[len(value) for value in values]
            if typ=="16":
                assert set(values[0])==set(values[2])
                assert all(values[0][key][0]+values[2][key][0]==0 and
                           values[0][key][1]+values[2][key][1]==0
                           for key in values[0])
                assert not values[1] and not values[3]
            else:
                assert not values[0] and not values[1]
        covector_support[mode]=row
    assert covector_support=={"momentum":{"16":[54,0,54,0],"128":[0,0]},
                              "d0":{"16":[238,0,238,0],"128":[0,0]}}
    exterior_highest=json.loads((BASE/"theta11_target_highest_fast_j3_16.json").read_text())
    pivot_keys=[(tuple(p["radical"]),tuple(p["active"])) for p in pivots]
    exterior_matrix=[]
    for vector in exterior_highest["basis"]:
        values={(tuple(r),tuple(a)):(joint.rational(c) if isinstance(c,list)
                                     else Fraction(c)) for r,a,c in vector}
        exterior_matrix.append([values.get(key,Fraction(0)) for key in pivot_keys])
    assert joint.rank(exterior_matrix)==12
    scalar=json.loads(scalar_path.read_text())
    indices=[scalar["source_kernel_free_relation_indices"].index(free)
             for free in free_labels]
    rows=[[joint.rational(scalar["scalar_rows"][row][i]) for i in indices]
          for row in (18,20)]
    determinant=rows[0][0]*rows[1][1]-rows[0][1]*rows[1][0]
    assert determinant
    kernel=json.loads(kernel_path.read_text())
    assert kernel["passed"] and free_labels==tuple(kernel["source_free_kernel_labels"][i]
                                                 for i in kernel["selected_j6_scalar_positive_kernel_vector_indices"])
    report={
        "schema":"direct-splitting-fourform330-theta12-j8-84n-sector-repair-v1",
        "passed":True,
        "selected_j8_physical_masks":12,
        "real_imag_rows":24,
        "source_free_labels":list(free_labels),
        "k8_84n_correction_columns":32,
        "branch_preadjoint_coefficient_support":support,
        "correction_rank":correction_rank,
        "correction_plus_two_source_rank":augmented_rank,
        "source_quotient_rank":augmented_rank-correction_rank,
        "exact_correction_solution_sparse_rows":[
            [[copy,[value.numerator,value.denominator]]
             for copy,value in enumerate(solution) if value]
            for solution in solutions],
        "all_24_selected_real_imag_rows_cancelled_for_both":True,
        "full_highest_covector_preadjoint_support":covector_support,
        "swapped_exterior_pivot_injection_rank":12,
        "source_responses":[[[value.numerator,value.denominator] for value in column]
                            for column in source_columns],
        "j6_scalar_minor":[determinant.numerator,determinant.denominator],
        "bindings":{str(path.relative_to(ROOT)):digest(path) for path in
                    (pair_path,source_path,correction_path,relation_path,
                     scalar_path,preflight_path,kernel_path,JOIN,batch.W,batch.PHASE,
                     BASE/"theta11_target_highest_fast_j3_16.json",
                     BASE/"theta11_pair_j3_128.json")},
        "boundary":"Two fixed j6-scalar sources admit exact k8/84n correction in the complete j8 invariant W16 copy0-minus-copy2 channel: 12 exterior copies are detected by the swapped pivot masks; all other W16/W128 covectors and external branches vanish preadjointly for this source/correction type. This does not establish a full first lift because corrections may spill into earlier other target sectors or later grades, and other leading sources remain open.",
    }
    output=BASE/"theta12_j8_84n_sector_repair_v1.json"
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),"ranks":[correction_rank,augmented_rank],
                      "source_quotient_rank":augmented_rank-correction_rank,
                      "solution_supports":[sum(bool(value) for value in row)
                                           for row in solutions],
                      "j6_scalar_minor":report["j6_scalar_minor"]}))


if __name__=="__main__":main()
