#!/usr/bin/env python3
"""Exact twelve-mask j8 necessary gate for two j6-scalar source lines."""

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
        "schema":"direct-splitting-fourform330-theta12-j8-j6scalar-pilot-v1",
        "passed":True,
        "selected_j8_physical_masks":12,
        "real_imag_rows":24,
        "source_free_labels":list(free_labels),
        "k8_84n_correction_columns":32,
        "branch_preadjoint_coefficient_support":support,
        "correction_rank":correction_rank,
        "correction_plus_two_source_rank":augmented_rank,
        "source_quotient_rank":augmented_rank-correction_rank,
        "source_responses":[[[value.numerator,value.denominator] for value in column]
                            for column in source_columns],
        "j6_scalar_minor":[determinant.numerator,determinant.denominator],
        "bindings":{str(path.relative_to(ROOT)):digest(path) for path in
                    (pair_path,source_path,correction_path,relation_path,
                     scalar_path,preflight_path,kernel_path,JOIN,batch.W,batch.PHASE)},
        "boundary":"Twelve selected physical j8 W16 copy0-minus-copy2 masks and two displayed j6-scalar source relations. All k9 corrections and k8 branches except84n vanish preadjointly on these rows. A positive quotient would exclude only this displayed source plane; zero quotient is not a full first lift. Previous j6/j7 compatibility is selected-row only.",
    }
    output=BASE/"theta12_j8_j6scalar_pilot_v1.json"
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),"ranks":[correction_rank,augmented_rank],
                      "source_quotient_rank":augmented_rank-correction_rank,
                      "j6_scalar_minor":report["j6_scalar_minor"]}))


if __name__=="__main__":main()
