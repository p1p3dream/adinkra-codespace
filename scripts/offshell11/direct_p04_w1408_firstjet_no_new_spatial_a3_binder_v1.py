#!/usr/bin/env python3
"""Bind W1408 first-jet old-A3 image completeness modulo old BF."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
FIRST = BASE / "w1408_full_firstjet_nonold_quotient_v1.json"
OLD_OVERLAP = BASE / "w1408_old_overlap_oldcopy_screen_v1.json"
REMAINDER = BASE / "w1408_full_quotient_kernel_oldcopy_v1.json"
W320_SOURCE = BASE / "w320_mixed_raw69_hom_span_v1.json"
W320_CONSTANT = BASE / "w320_mixed_constant_source_basis_v1.json"
W320_RETURN = BASE / "w320_a3_return_degree1_explicit_basis_v1.json"
CYCLIC = BASE / "old_a3_spatial_output_cyclicity_v1.json"
W1408_SOURCE_COV = BASE / "w1408_raw_source_covariance_v1.json"
W1408_RETURN_COV = BASE / "w1408_a3_return_covariance_v1.json"
OUT = BASE / "w1408_firstjet_no_new_spatial_a3_binder_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (FIRST, OLD_OVERLAP, REMAINDER, W320_SOURCE,
             W320_CONSTANT, W320_RETURN, CYCLIC,
             W1408_SOURCE_COV, W1408_RETURN_COV)
    first, overlap, remainder, wsource, wconstant, wreturn, cyclic, scov, rcov = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (first, overlap, remainder, wsource, wconstant,
                wreturn, cyclic, scov, rcov))
    assert first["raw_equivariant_firstjet_columns"] == 32
    assert first["full_nonold_quotient_exact_rank"] == 11
    assert first["full_nonold_quotient_exact_kernel_dimension"] == 21
    assert first["explicit_kernel_families"] == {
        "degree_one_sources_landing_old_overlap": 9,
        "pair_gamma_minus_matched_degree_one": 6,
        "momentum_contraction_return_factors_old_BF": 6,
    }
    assert wsource["raw_degree_one_source_orders"] == 69
    assert wconstant["linear_outer_envelope_columns"] == 87
    assert wreturn["two_by_two_determinant"] == -77
    assert cyclic["seed_triple"] == [3, 4, 5]
    assert cyclic["seed_spinor"] == 0
    assert overlap["per_source_type"].keys() == {
        "form1", "form2", "form3", "hook1", "hook2"}
    assert remainder["per_source_type"].keys() == {
        "form2", "form3", "hook2", "hook3"}
    for item in overlap["per_source_type"].values():
        assert item["W320_selected_output_exact_rank"] == (
            item["joined_W320_W1408_exact_rank"])
        assert item["W1408_180_scaled_response_as_W320_coefficients"] is not None
    for item in remainder["per_source_type"].values():
        assert item["W320_selected_output_exact_rank"] == (
            item["joined_W320_W1408_exact_rank"])
        assert len(item["coefficients_for_180_times_W1408_families"]) == 3
    report = {
        "schema": "direct-p04-w1408-firstjet-no-new-spatial-a3-binder-v1",
        "passed": True,
        "W1408_firstjet_outer_dimension": 32,
        "nonold_quotient_rank": 11,
        "nonold_quotient_kernel_dimension": 21,
        "kernel_families": first["explicit_kernel_families"],
        "W320_firstjet_outer_dimension": 87,
        "physical_source_rows_replayed_in_old_overlap_screen": sum(
            item["physical_generator_charge_rows"]
            for item in overlap["per_source_type"].values()),
        "physical_source_rows_replayed_in_remaining_family_screen": sum(
            item["physical_generator_charge_rows"]
            for item in remainder["per_source_type"].values()),
        "conclusion": "At p=e0, for the complete specified 32-column W1408 equivariant degree-one old-A3 source-return outer envelope, every linear combination whose spatial output lies in the old BF image on all projected physical auxiliary inputs has exactly the same spatial old-A3 response as a linear combination of the 87 existing W320 first-jet outer columns. Thus W1408 does not enlarge the degree-one old-BF-valued spatial old-A3 repair image in this category.",
        "proof": "The exact 1120-dimensional non-old quotient test has rank 11, leaving a complete explicit 21-dimensional kernel: nine old-overlap sources, six pair-return relations and six momentum-contraction returns. Complete physical-input screens give exact W320 coefficient identities for every kernel family on the seed output row, with form copies sharing the same typed maps. The seed output generates the 3840-dimensional spatial target under Spin10, and all source/return maps are typed equivariant tensor contractions. Since the complete projected physical auxiliary domain is Spin10-invariant, each seed-row identity propagates to every spatial output. Linearity covers the entire 21-dimensional kernel. The W320 Hom and return-count certificates establish that the comparison columns span the specified W320 first-jet envelope.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Fixed nonzero timelike momentum and spatial old-three-form outputs, degree-one linear outer envelopes with the fixed ten-copy auxiliary source and typed projected physical inputs. This is an old-A3 response-image theorem, not a factorized-field equivalence, gauge-complex theorem, temporal-output identity, full-momentum regularity statement, closure or irreducibility proof. It does not exclude W1408 contributions to other arrows or W1408 terms at higher derivative degrees.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["physical_source_rows_replayed_in_old_overlap_screen"],
          report["physical_source_rows_replayed_in_remaining_family_screen"])


if __name__ == "__main__":
    main()
