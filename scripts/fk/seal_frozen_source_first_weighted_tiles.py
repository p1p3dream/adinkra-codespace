#!/usr/bin/env python3
"""Certify the first actual normal pivots of the frozen weighted rank grid."""

import argparse
import hashlib
import json
from math import comb
from pathlib import Path


def verify(root):
    d=root/"physical-dual-typed-first-local-gauge-20261119"
    p={
        "weights":d/"frozen-source-weighted-normal-rank-profile.json",
        "strict_normal":d/"frozen-strict-normal-elementary-divisors.json",
        "flat_matter":d/"frozen-flat-A3-null-complete-kernel.json",
        "grade31":d/"frozen-null-full-source-high-grades.json",
        "grade31_literal":d/"frozen-null-g31-source-flat-matter-witness.json",
        "grade29":d/"frozen-null-grade29-complete-ordinary-kernel.json",
        "grade27":d/"frozen-null-grade27-complete-ordinary-kernel.json",
    }
    r={k:json.loads(v.read_bytes()) for k,v in p.items()}
    assert r["strict_normal"]["normal_exponent_two_or_higher_multiplicity"]==0
    assert r["grade31"]["grade31_A3_high_frame_formal_ranks"]==[576,576]
    assert r["grade31_literal"]["metric_is_literal_gradient"]
    assert r["grade31_literal"]["ordinary_G4_and_derived_Rarita_are_zero"]
    assert r["grade31_literal"]["source_radical_degree"]==14
    counts=r["flat_matter"]["C_kernel_counts_per_active_coefficient"]
    assert tuple(counts[str(g)] for g in (14,15,16))==(2145,432,36)
    assert r["flat_matter"]["b_socle_parameters_per_active_coefficient"]==9
    min_active=256
    right_multiplicity=256
    regular=min_active*right_multiplicity
    raw={g:z["curvature_rank"] for g,z in r["grade31"]["kernel_counts_on_a_minimal_Clifford_column"].items()}
    raw["29"]=r["grade29"]["ordinary_curvature_rank"]
    raw["27"]=r["grade27"]["exact_curvature_rank"]
    assert raw=={"31":11520,"33":0,"35":0,"29":244992,"27":2366464}
    graded={}
    def c(r):
        return comb(16,r) if 0<=r<=16 else 0
    for g in (35,33,31,29,27):
        # Tau weights are beta=-g-1. Metric external weights are 0,2,4.
        # Literal A3 has weight 0 on p wedge C, 2 on the transverse
        # and double-null pieces, and 4 on n wedge C.
        k=(g+1)//2
        h=45*c(k)+9*c(k+1)+c(k+2)
        A=36*c(k)+93*c(k+1)+36*c(k+2)
        null={35:0,33:0,31:36,29:441,27:2145}[g]
        assert A>=null
        assert (h+A-null)*min_active==raw[str(g)]
        graded[g]={"metric_target_per_active_coefficient":h,
                   "literal_A3_target_per_active_coefficient":A,
                   "strict_flat_A3_subspace_per_active_coefficient":null,
                   "all_independent_curvatures_reached_on_regular_PBW":(h+A-null)*regular}
    # Grade 31 reaches *every* top transverse flat A3 at fixed zero metric
    # rank, so the entire precursor degree is covered by combining the
    # known metric rank and this actual flat image.
    assert graded[31]["metric_target_per_active_coefficient"]==45
    assert graded[31]["literal_A3_target_per_active_coefficient"]==36
    assert graded[33]["literal_A3_target_per_active_coefficient"]==0
    assert graded[35]["literal_A3_target_per_active_coefficient"]==0
    ex1={"35_to_31":0,"33_to_29":0,"31_to_27":36*regular}
    assert ex1["31_to_27"]==r["strict_normal"]["socle_rank_first_normal"]
    r31,r27=raw["31"]*right_multiplicity,raw["27"]*right_multiplicity
    prefix=r31+r27+ex1["31_to_27"]
    assert prefix==611123200
    return {
        "schema":"11d-frozen-source-first-weighted-normal-tiles-v1",
        "scope":"Exact first-normal connecting ranks for source total grades 35,33,31, and their initial weighted prefix ranks on the full ordinary frozen source.",
        "input_sha256":{k:hashlib.sha256(v.read_bytes()).hexdigest() for k,v in p.items()},
        "independent_strict_target_capacities_and_actual_source_parity":graded,
        "precursor_grade31_exact_rank":81*regular,
        "exact_exponent_one_multiplicity_by_tile":ex1,
        "settled_rank_prefix_beta_minus28_alpha_minus32":prefix,
        "settled_previous_rank_prefix_beta_minus28_alpha_minus28":r27,
        "settled_previous_rank_prefix_beta_minus32_alpha_minus32":r31,
        "unit_grade29_rank_on_regular_PBW":raw["29"]*right_multiplicity,
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    text=json.dumps(verify(a.results),indent=2,sort_keys=True)+"\n"
    if a.output:
        a.output.write_text(text)
    else:
        print(text,end="")
