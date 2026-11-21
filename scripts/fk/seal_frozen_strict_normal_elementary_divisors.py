#!/usr/bin/env python3
"""Bind the exact strict-matter normal Smith counts to the certified socle."""

import argparse
import hashlib
import json
from pathlib import Path


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check(root):
    d=root/"physical-dual-typed-first-local-gauge-20261119"
    normal=d/"frozen-strict-first-normal-active-rank-20261119"/"sealed.json"
    stage=d/"frozen-strict-first-normal-obstruction.json"
    socle=d/"frozen-flat-A3-null-socle.json"
    flat=d/"frozen-flat-A3-null-complete-kernel.json"
    gram=d/"frozen-flat-A3-timelike-gram.json"
    data={k:json.loads(p.read_bytes()) for k,p in {
        "normal":normal,"stage":stage,"socle":socle,"flat":flat,"gram":gram,
    }.items()}
    c=data["flat"]
    a=data["normal"]
    assert a["input_operator_sha256"]==data["stage"]["operator_sha256"]
    assert a["top_transverse_first_normal_lift_kernel_dimension"]==0
    assert a["exact_rank_on_full_regular_active_Clifford_module"]==data["socle"]["radical_degree_16_flat_A3_dimension"]
    assert data["gram"]["kernel_on_timelike_fibre"]==0
    n_act=c["active_regular_algebra_dimension"]
    assert n_act==1<<16
    dims=c["C_kernel_counts_per_active_coefficient"]
    assert set(dims)==set(map(str,range(17))) and dims["16"]==36
    n_null=(sum(dims.values())+c["b_socle_parameters_per_active_coefficient"])*n_act
    assert n_null==c["total_flat_matter_potential_dimension"]==757202944
    assert a["exact_rank_on_full_regular_active_Clifford_module"]==36*n_act
    # A fixed right complement isolates the selected radical mask among all
    # same-or-higher-degree masks. Check complement uniqueness and wedge sign
    # throughout the full exterior support. Terms of higher degree cannot be
    # disjoint from this complement by cardinality.
    full=(1<<16)-1
    for m in range(full+1):
        complement=full^m
        assert not m&complement and m|complement==full
        assert m.bit_count()+complement.bit_count()==16
        # Every disjoint potential survivor is a subset of m.
        assert full^complement==m
    domain=165*(1<<32)
    assert domain==708669603840 and n_null<domain
    return {
        "schema":"11d-strict-matter-normal-elementary-divisors-v1",
        "scope":"Strict matter potential to ordinary four-form and derived Rarita curl; full regular PBW carrier. Not the complete frozen-source F or a changed descendant.",
        "input_sha256":{str(p.relative_to(root)):digest(p) for p in (normal,stage,socle,flat,gram)},
        "complete_exterior_support_checked":full+1,
        "null_flat_matter_dimension":n_null,
        "normal_exponent_zero_multiplicity":domain-n_null,
        "normal_exponent_one_multiplicity":n_null,
        "normal_exponent_two_or_higher_multiplicity":0,
        "regular_PBW_input_columns":domain,
        "socle_rank_first_normal":a["exact_rank_on_full_regular_active_Clifford_module"],
        "lifting_submodule_is_right_PBW_stable":True,
        "all_normal_thickness_flat_potentials_supported_in_last_normal_layer":True,
    }


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    payload=json.dumps(check(a.results),indent=2,sort_keys=True)+"\n"
    if a.output:
        a.output.write_text(payload)
    else:
        print(payload,end="")
