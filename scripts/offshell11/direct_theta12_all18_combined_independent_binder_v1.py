#!/usr/bin/env python3
"""Independent binding and selected-source ABI audit for the all-18 gate."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def read(name, expected):
    path = D / name
    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    assert digest == expected, (name, digest)
    value = json.loads(raw)
    assert value["passed"] is True, name
    return value


def frac(pair):
    return Fraction(*pair)


producer = read("theta12_all18_selected_first_lift_binder_v1.json", "5bf25e55d39c6189e3ad7ba061341459006593dbee9a8af4a0958507bffd5e45")
prior = read("theta12_prior428_selected_kernel_completeness_independent_v1.json", "7b8cd0bee18e39ed75ef4c8fbd1f619807856bbb27bd9d19e70aade1b71f2cfa")
quotient = read("theta12_all18_relaxed_exact_independent_v1.json", "c2554016238549ab1ba8a0fccfad77f17907d29097782f48c6feb959376a15a3")
source = read("theta12_all18_complete_source_response_v1.json", "59771b1f8bcf4eff4bc14a7122b9b27aff9d8f155b3afeb4b5a68d8793657cd5")
adjoint = read("theta12_all18_new_k7_84n_allrows_adjoint_audit_v1.json", "23856e6cbdb3a2044a41c3e7a259e15927a224f924ee31417911a1b8b0089ccc")
scalar = read("theta12_all18_scalar_dual_rowspace_v1.json", "9db8893cfce4da9e577d318305fc7e7c27652f9cd4b07dc8cf0907fd291b3f60")
labels = [34, 35, 36]
canaries = {}
for label, expected in [(34, "68da5de013a76a5424909431f4d45e1422dbc47c64ca6e8920e66a40cd20f223"),
                        (35, "123e5257f5e95f75c1b2b4f9669f3c1a1883b220ebb7f5519d5d5fe871c70ba6"),
                        (36, "544add55992c898a6006b3f28d2db18469c147591b778bfacb9c98dfa1738a0e")]:
    canaries[label] = read(f"theta12_all18_free{label}_k7_84n_forward_canary_v1.json", expected)

assert producer["complete_prior_selected_source_projection_dimension"] == 18
assert producer["relaxed_target_real_rows"] == 1172
assert producer["complete_relaxed_correction_columns"] == 513
assert producer["exact_correction_rank"] == 420
assert producer["exact_source_quotient_rank"] == 4
assert producer["exact_source_quotient_kernel_dimension"] == 14
assert prior["projected_source_kernel_dimension"] == 18
assert quotient["correction_columns"] == 513
assert quotient["source_columns"] == 18
assert quotient["source_quotient_rank"] == 4
assert source["source_labels"] == scalar["source_labels"]
assert len(source["complete_source_columns"]) == 18
assert all(len(column) == 1172 for column in source["complete_source_columns"])
assert adjoint["exact_real_imag_checks"] == 3 * 356
assert adjoint["target_complex_rows"] == 178

for label in labels:
    j = source["source_labels"].index(label)
    response = source["new_k7_84n_j7_rows"][str(label)]
    assert len(response) == 356
    assert source["complete_source_columns"][j][428:784] == response
    canary = canaries[label]
    assert canary["free_source_label"] == label
    assert canary["target"] == {"grade": 7, "row": 0}
    assert canary["value"] == response[:2]
    assert frac(canary["one_record_doubling_mutation"]["doubling_delta"][0]) != 0
    assert canary["source_highest_combined_terms"] == adjoint["combined_highest_supports"][str(label)]

assert len(scalar["scalar_from_obstruction"]) == 4
assert len(source["four_existing_dual_responses"]) == 4
assert len(source["four_scalar_rows"]) == 4
for srow, coefficients in zip(source["four_scalar_rows"], scalar["scalar_from_obstruction"]):
    for j in range(18):
        got = sum(frac(c) * frac(source["four_existing_dual_responses"][i][j])
                  for i, c in enumerate(coefficients))
        assert got == frac(srow[j]), (j, got, frac(srow[j]))
assert scalar["lower_correction_max_radical_degree"] <= 4
assert scalar["target_min_radical_degree"] >= 6

for path, expected in producer["bindings"].items():
    assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == expected, path

result = {
    "schema": "strict330-theta12-all18-combined-independent-binder-v1",
    "passed": True,
    "scope": "Independent binding of the complete prior selected428 source kernel, exact relaxed 1172x513 correction quotient, all 1068 new k7/84n j7 source-response coefficients, three original-forward Hodge/R-J single-cell mutation canaries, and four j7/j8 scalar-row identities. This is a necessary selected-target first-lift statement only, not a sufficient lift, entire target, intrinsic Fhat, physical quotient, or off-shell existence claim.",
    "source_labels": source["source_labels"],
    "prior_selected_kernel_dimension": 18,
    "correction_columns": 513,
    "correction_rank": 420,
    "source_quotient_rank": 4,
    "source_quotient_kernel_dimension": 14,
    "new_j7_real_imag_checks": 1068,
    "forward_canary_labels": labels,
    "scalar_row_identities": 72,
    "producer_binder_sha256": "5bf25e55d39c6189e3ad7ba061341459006593dbee9a8af4a0958507bffd5e45",
    "prior_independent_sha256": "7b8cd0bee18e39ed75ef4c8fbd1f619807856bbb27bd9d19e70aade1b71f2cfa",
    "quotient_independent_sha256": "c2554016238549ab1ba8a0fccfad77f17907d29097782f48c6feb959376a15a3",
    "adjoint_sha256": "23856e6cbdb3a2044a41c3e7a259e15927a224f924ee31417911a1b8b0089ccc",
    "canary_sha256": {str(label): hashlib.sha256((D / f"theta12_all18_free{label}_k7_84n_forward_canary_v1.json").read_bytes()).hexdigest() for label in labels},
}
out = D / "theta12_all18_combined_independent_binder_v1.json"
out.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
print(out)
print(hashlib.sha256(out.read_bytes()).hexdigest())
