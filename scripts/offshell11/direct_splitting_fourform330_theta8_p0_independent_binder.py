#!/usr/bin/env python3
"""Bind independent exact audits of the fixed theta-eight p=0 symbol source."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = BASE / "theta8_leading_28term_p0_independent_binder.json"


def read(name):
    path = BASE / name
    data = json.loads(path.read_text())
    assert data["passed"], path
    return path, data


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    names = {
        "source_abi": "theta8_leading_28term_full_source_abi_independent_audit.json",
        "source_covariance": "theta8_leading_28term_source_covariance_independent_audit.json",
        "abstract_lie": "theta8_leading_28term_abstract_lie_bind.json",
        "projected_symbol": "theta8_leading_28term_full_symbol_independent_audit.json",
        "scalar": "theta8_leading_28term_scalar_independent_audit.json",
        "scalar_target": "theta4_scalar_target_independent_audit.json",
        "mutation": "theta8_leading_28term_full_j2_independent_audit.json",
        "primary": "theta8_leading_28term_full_symbol_receipt.json",
    }
    receipts = {label: read(name) for label, name in names.items()}
    abi = receipts["source_abi"][1]
    cov = receipts["source_covariance"][1]
    lie = receipts["abstract_lie"][1]
    projected = receipts["projected_symbol"][1]
    scalar = receipts["scalar"][1]
    mutation = receipts["mutation"][1]
    assert abi["all_physical_source_records_exact"] == 24411536
    assert cov["group_counts"] == {"3:84p": 3, "4:126": 13, "4:36": 9, "5:84n": 3}
    assert cov["all_28_selected_highest_four_raising_residuals_zero"]
    assert cov["external_inverse_gram_4root_coevaluation_dimensions"] == {"2": 36, "3": 84, "4": 126}
    assert cov["corrected_spinor_map_4root_intertwining"]
    assert lie["aggregate_records_each_root"] == 4179632
    assert lie["group_root_checks"] == 16 and lie["all_residuals_zero"]
    assert lie["single_source_mutation_nonzero_each_check"]
    assert projected["source_abi_independent_sha256"] == digest(receipts["source_abi"][0])
    assert scalar["projected_d_independent_sha256"] == digest(receipts["projected_symbol"][0])
    assert scalar["direct_scalar_coordinates"] == [[3717120, 0], [-50181120, 0]]
    assert scalar["all_physical_records_scanned"] == 24411536
    assert all(projected["grades"][str(k)]["independent_reducer"]["nonzero"] == 0 for k in (2, 3, 4, 5))
    assert mutation["passed"]
    # Coevaluation pairs opposite weights. A weight-zero vector killed by
    # every positive simple root in a finite-dimensional semisimple module
    # belongs to the trivial representation.
    report = {
        "schema": "direct-splitting-fourform330-theta8-p0-independent-binder-v1",
        "passed": True,
        "fixed_source_terms": 28,
        "physical_source_records": 24411536,
        "spin9_source_covariance": "weight-zero coevaluation, all four abstract simple-root residuals zero, corrected physical intertwiner",
        "projected_ordinary_derivative_zero_all_target_radical_grades": [2, 3, 4, 5],
        "scalar_coordinates": [[3717120, 0], [-50181120, 0]],
        "nonzero_source_mutation_control": True,
        "input_sha256": {str(path.relative_to(ROOT)): digest(path) for path, _ in receipts.values()},
        "scope": "One fixed Spin9-scalar theta-eight source at p=0 has zero full projected ordinary derivative and nonzero L330 scalar. No nonzero-momentum lift, C_sigma membership, or Fhat transfer is inferred.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(digest(OUT))


if __name__ == "__main__":
    main()
