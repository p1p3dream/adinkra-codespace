#!/usr/bin/env python3
"""Bind the exact W1408 first-jet non-old quotient classification."""

import hashlib
import json
from pathlib import Path

from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
SOURCE = BASE / "w1408_nonold_source_screen_v1.json"
KERNEL = BASE / "w1408_source_old_overlap_kernel_v1.json"
ORBIT = BASE / "w1408_nonold_functional_orbit_v1.json"
JOINT = BASE / "w1408_nonold_joint_source_screen_v2.json"
COMMON = BASE / "w1408_spatial_common_image_v1.json"
MOMENTUM = BASE / "w1408_momentum_return_old_factor_v1.json"
INTERSECTION = BASE / "w1408_old_intersection_exact_v1.json"
OUT = BASE / "w1408_full_firstjet_nonold_quotient_v1.json"
COPIES = {"form1": 2, "form2": 2, "form3": 2,
          "hook1": 1, "hook2": 1, "hook3": 1}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (SPAN, SOURCE, KERNEL, ORBIT, JOINT, COMMON,
             MOMENTUM, INTERSECTION)
    data = [json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in data)
    span, source, kernel, orbit, joint, common, momentum, intersection = data
    assert orbit["exact_orbit_rank"] == 1120
    assert intersection["W1408_return_mod_old_BF_exact_dimension"] == 1120
    assert common["joined_exact_rational_rank"] == 1440
    assert common["pair_gamma_image_contained_in_old_plus_constant"]
    assert momentum["sparse_cells_checked"] == 11520
    assert joint["momentum_contraction_quotient_nonzero_basis_responses"] == 0
    columns = basis_columns(span)
    assert len(columns) == 32
    degree_one = sum(mode == 0 for _, _, _, mode in columns)
    pair_gamma = sum(mode == 1 for _, _, _, mode in columns)
    momentum_contraction = sum(mode == 2 for _, _, _, mode in columns)
    assert (degree_one, pair_gamma, momentum_contraction) == (20, 6, 6)
    per_type = {}
    total_rank = 0
    old_overlap_kernel = 0
    pair_relations = 0
    momentum_kernel = 0
    for name, copies in COPIES.items():
        item = source["source_screen"][name]
        full = kernel["physical_source_tests"][name]
        assert full["physical_generator_charge_rows_checked"] == (
            len(__import__("p04_aux_mixed_y_gauge_gate").INDEX[name]) * 32)
        linear_columns = item["degree_one_source_columns_per_copy"]
        quotient_rank = item["exact_rank_against_six_row_quotient_dual"]
        assert linear_columns - quotient_rank == 1
        for copy in range(copies):
            per_type[f"{name}:copy{copy}"] = {
                "degree_one_columns": linear_columns,
                "constant_source_pair_gamma_columns": (
                    1 if name in joint["physical_joint_source_screen"] else 0),
                "constant_source_momentum_columns": (
                    1 if name in joint["physical_joint_source_screen"] else 0),
                "full_nonold_quotient_rank": quotient_rank,
                "old_overlap_degree_one_kernel_dimension": 1,
            }
            total_rank += quotient_rank
            old_overlap_kernel += 1
            if name in joint["physical_joint_source_screen"]:
                joined = joint["physical_joint_source_screen"][name]
                assert joined["first_quotient_response_difference"] is None
                assert joined["exact_joint_rank"] == quotient_rank
                pair_relations += 1
                momentum_kernel += 1
    assert total_rank == 11
    assert (old_overlap_kernel, pair_relations, momentum_kernel) == (9, 6, 6)
    assert len(columns) - total_rank == 21
    report = {
        "schema": "direct-p04-w1408-full-firstjet-nonold-quotient-v1",
        "passed": True,
        "raw_equivariant_firstjet_columns": len(columns),
        "degree_one_source_constant_return_columns": degree_one,
        "constant_source_pair_gamma_return_columns": pair_gamma,
        "constant_source_momentum_contraction_return_columns": momentum_contraction,
        "full_nonold_quotient_exact_rank": total_rank,
        "full_nonold_quotient_exact_kernel_dimension": 21,
        "explicit_kernel_families": {
            "degree_one_sources_landing_old_overlap": old_overlap_kernel,
            "pair_gamma_minus_matched_degree_one": pair_relations,
            "momentum_contraction_return_factors_old_BF": momentum_kernel,
        },
        "per_source_copy": per_type,
        "target_nonold_quotient_dimension": 1120,
        "proof": "The six-row functional has full 1120-dimensional Spin10 orbit in the dual of the W1408/old-BF return quotient. Its exact physical input screen gives degree-one source rank 11 across copies. Nine explicit source-kernel combinations land in the exact old overlap on all physical inputs. The exact 1440-dimensional common-image theorem puts the pair-gamma return in old BF plus constant W1408 image; its six source compositions equal matched degree-one responses under the six-row functional on all physical inputs. Spin10 covariance and orbit completeness promote these to full quotient relations. The momentum-contraction return factors through old BF. The 9+6+6 explicit independent kernel relations give nullity 21, matching rank 11 of 32.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "The full 32-channel W1408 equivariant first-jet linear outer envelope on projected physical auxiliary inputs, spatial old-A3 outputs, and p=e0, modulo the exact old-BF return image. It is a necessary quotient constraint on any P04 repair in this class. It does not prove factorization into new fields, gauge descent, other arrows, supersymmetry closure or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), total_rank, len(columns) - total_rank)


if __name__ == "__main__":
    main()
