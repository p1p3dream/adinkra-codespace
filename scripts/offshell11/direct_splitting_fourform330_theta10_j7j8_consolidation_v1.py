#!/usr/bin/env python3
"""Consolidate the exact all-18 j7/j8 scalar first-lift obstruction."""

import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_all18_j7j8_scalar_no_first_lift_consolidation_v1.json"
NAMES={
    "prior":"theta12_prior428_selected_kernel_completeness_independent_v1.json",
    "producer":"theta12_all18_selected_first_lift_binder_v1.json",
    "combined":"theta12_all18_combined_independent_binder_v1.json",
    "inventory":"theta12_six_full_relaxed_complete_mod_v1.json",
    "source":"theta12_all18_complete_source_response_v1.json",
    "adjoint":"theta12_all18_new_k7_84n_allrows_adjoint_audit_v1.json",
    "scalar":"theta12_all18_scalar_dual_rowspace_v1.json",
    "quotient":"theta12_all18_relaxed_exact_quotient_v1.json",
    "independent":"theta12_all18_relaxed_exact_independent_v1.json",
    "abi":"theta12_six_missing159_abi_binder_independent_v1.json",
}
CANARIES={label:BASE/f"theta12_all18_free{label}_k7_84n_forward_canary_v1.json"
          for label in (34,35,36)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths={name:BASE/filename for name,filename in NAMES.items()}
    data={name:json.loads(path.read_text()) for name,path in paths.items()}
    assert all(item["passed"] for item in data.values())
    canaries={label:json.loads(path.read_text()) for label,path in CANARIES.items()}
    assert all(item["passed"] for item in canaries.values())
    prior,producer,combined=data["prior"],data["producer"],data["combined"]
    inventory,source,adjoint=data["inventory"],data["source"],data["adjoint"]
    scalar,quotient,independent,abi=(data[name] for name in
                                    ("scalar","quotient","independent","abi"))
    assert combined["prior_independent_sha256"]==sha(paths["prior"])
    assert combined["producer_binder_sha256"]==sha(paths["producer"])
    assert combined["quotient_independent_sha256"]==sha(paths["independent"])
    assert combined["adjoint_sha256"]==sha(paths["adjoint"])
    for label,path in CANARIES.items():
        assert combined["canary_sha256"][str(label)]==sha(path)
        assert canaries[label]["free_source_label"]==label
        assert canaries[label]["action_hits"]>0
    labels=combined["source_labels"]
    assert len(labels)==18 and len(set(labels))==18
    assert labels==source["source_labels"]==scalar["source_labels"]==quotient["source_labels"]
    assert prior["projected_source_kernel_dimension"]==18
    assert producer["complete_prior_selected_source_projection_dimension"]==18
    assert combined["prior_selected_kernel_dimension"]==18
    assert inventory["old_corrections"]==235
    assert inventory["high_corrections"]==119
    assert inventory["new_missing_corrections"]==159
    assert inventory["total_relaxed_corrections"]==513
    assert sum(abi["source_labels"].values())==159
    assert abi["allcopy_physical_adjoint_coefficients"]==71684
    assert producer["complete_relaxed_correction_columns"]==513
    assert quotient["correction_columns"]==independent["correction_columns"]==combined["correction_columns"]==513
    assert quotient["target_real_rows"]==independent["target_rows"]==1172
    assert quotient["exact_correction_rank"]==combined["correction_rank"]==420
    assert quotient["source_quotient_rank"]==independent["source_quotient_rank"]==combined["source_quotient_rank"]==4
    assert quotient["source_quotient_kernel_dimension"]==combined["source_quotient_kernel_dimension"]==14
    assert independent["source_columns"]==18
    assert independent["dual_correction_zero_checks"]==2052
    assert independent["relation_scalar_zero_checks"]==56
    assert independent["relation_full_row_equalities"]==16408
    assert scalar["scalar_row_identity_checks"]==combined["scalar_row_identities"]==72
    assert len(scalar["scalar_from_obstruction"])==4
    assert all(len(row)==4 for row in scalar["scalar_from_obstruction"])
    assert scalar["lower_correction_max_radical_degree"]==4
    assert scalar["target_min_radical_degree"]==6
    assert adjoint["exact_real_imag_checks"]==combined["new_j7_real_imag_checks"]==1068
    report={
        "schema":"strict330-theta10-j7j8-selected-first-lift-scalar-obstruction-consolidation-v1",
        "passed":True,
        "complete_prior_selected_source_projection_dimension":18,
        "relaxed_correction_inventory":{"prior":235,"higher":119,"missing_added":159,"total":513},
        "selected_target_real_rows":1172,
        "exact_correction_rank":420,
        "source_quotient_rank":4,
        "selected_source_kernel_dimension":14,
        "four_j7_j8_scalar_rows_zero_on_selected_first_lift_kernel":True,
        "independent_full_row_and_scalar_checks":{"full_row_equalities":16408,
                                                   "scalar_zero_checks":56,
                                                   "scalar_row_identities":72,
                                                   "new_j7_real_imag_checks":1068},
        "combined_independent_source_review_complete":True,
        "input_sha256":{str(path.relative_to(ROOT)):sha(path)
                        for path in (*paths.values(),*CANARIES.values())},
        "scope":"For a Spin9-invariant theta10-leading source in the strict P320 D A4=0 fourform330 construction, any regular local first momentum lift must pass the complete prior selected428 gate and the selected1172 target. The prior gate has exactly 18 source projections. A 513-direction relaxed correction family contains every invariant correction branch reaching the selected1172 rows; its exact quotient has a 14-dimensional source kernel on which all four real-form j7/j8 L330 scalar coordinates vanish. Spin9 averaging covers arbitrary regular corrections at fixed null momentum. This is a necessary selected-target obstruction, not a sufficient lift test, full target, intrinsic Fhat or physical-quotient result, other leading degree or parent class, or off-shell irreducibility theorem."
    }
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),flush=True)


if __name__=="__main__":
    main()
