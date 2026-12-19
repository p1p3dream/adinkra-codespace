#!/usr/bin/env python3
"""Bind the exact two matter-packet tests to the arbitrary-base theorem."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path


def certify(root,einstein,rarita):
    files={
        "Einstein":einstein,"Rarita":rarita,
        "first_jet":root/"physical-fk-frozen-arbitrary-base-universal-test-20261120/exact.json",
        "dual_solution_split":root/"physical-fk-frozen-universal-dual-split-20261120/exact.json",
        "quadratic_metric_packets":root/"physical-fk-frozen-universal-membership-packets-20261120/covariant-division.json",
        "divided_orbit_comparison":root/"physical-fk-frozen-universal-orthogonal-pair-20261120/full-boost-divisibility.json",
    }
    wire={k:v.read_bytes() for k,v in files.items()}
    z={k:json.loads(v) for k,v in wire.items()}
    E,R=z["Einstein"],z["Rarita"]
    assert E["schema"]=="11d-frozen-opposite-pair-complete-physical-membership-v1"
    assert E["sector"]=="Einstein" and E["exact_target_membership_over_Qi"]
    assert E["rank_joint_all_curvatures"]==121 and E["source_count"]==930
    if R["schema"]=="11d-frozen-rarita-matter-packet-exact-nested-surjection-v1":
        assert R["normalized_target_membership_over_Qi"] and R["full_curvature_rank_over_Qi"]==314
    else:
        assert R["schema"]==E["schema"] and R["sector"]=="Rarita"
        assert R["exact_target_membership_over_Qi"] and R["rank_joint_all_curvatures"]==314
    assert z["first_jet"]["null_line_jet_order"]==2 and z["first_jet"]["nonzero_linear_multiple_classes_at_least"]>=44
    assert z["first_jet"]["uniform_annihilator_exact_form"]=="(q)+m^d"
    assert z["dual_solution_split"]["split_vertex_weyl_summand_dimension"]==1144
    assert z["dual_solution_split"]["ordinary_free_factorization_exponent_bounds"]["Maxwell"]==2
    assert z["quadratic_metric_packets"]["quadratic_Einstein_and_Rarita_metric_packets_proved"]
    assert z["divided_orbit_comparison"]["full_orthogonal_pair_curvature_residual_is_zero"]
    return dict(schema="11d-frozen-universal-reachability-exact-quadratic-annihilator-v1",
                exact_uniform_momentum_annihilator="(q)+m^2",
                exact_uniform_power=2,
                quadratic_membership={s:True for s in ("Einstein","Rarita","Maxwell")},
                independent_lower_bound_witness_count=z["first_jet"]["nonzero_linear_multiple_classes_at_least"],
                receipts_sha256={k:sha256(v).hexdigest() for k,v in wire.items()},
                unchanged_source_and_selected_equations=True,arbitrary_central_coefficient_modules=True,
                independent_off_shell_K_constructed=False)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("root","einstein","rarita","out"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    z=certify(a.root,a.einstein,a.rarita)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True);f.write("\n")
    print(z["exact_uniform_momentum_annihilator"],flush=True)
