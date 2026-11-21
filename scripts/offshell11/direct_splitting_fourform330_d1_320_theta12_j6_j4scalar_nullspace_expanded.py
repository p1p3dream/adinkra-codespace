#!/usr/bin/env python3
"""Test selected j6 rows modulo the full prior correction nullspace."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_j4scalar_guided_expanded as guided
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import pair, row_rank

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    guided_path = BASE / "theta12_j6_j4scalar_guided_expanded_v1.json"
    null_path = BASE / "theta12_full_j5_exact_source_kernel_v3.tsv.correction_null"
    basis_path = BASE / "theta12_source_highest_fast_k6_84.json"
    preflight_path = BASE / "theta12_lift_preflight.json"
    guided_report = json.loads(guided_path.read_text())
    basis = json.loads(basis_path.read_text())
    assert guided_report["passed"] and basis["passed"]
    spinor, inverse_spinor = old.source_maps()
    masks, pair_path = guided.target_masks(spinor)
    assert masks == guided_report["target_masks"]
    _, inverse_action = batch.probe.actions()
    pre = json.loads(preflight_path.read_text())
    paction = {rho: (beta, psign)
               for beta, rho, psign in pre["momentum_active_spinor_entries"]}
    qd = guided.query(masks, "d0", inverse_action, spinor,
                      inverse_spinor, paction)
    null_lines = null_path.read_text().splitlines()
    assert null_lines[0] == "82 633 1200" and len(null_lines) == 83
    vectors = []
    active_labels = []
    for line in null_lines[1:]:
        parts = line.split()
        free = int(parts[0])
        weights = defaultdict(Fraction)
        for item in parts[1:]:
            column_text, value_text = item.split(":")
            column = int(column_text)
            if 517 <= column <= 567:
                weights[column - 517] += Fraction(value_text)
        if weights:
            active_labels.append(free)
            vectors.append(guided.combined_basis(basis["basis"], weights))
    assert len(vectors) == 8
    null_values = old.evaluate(qd, "84", vectors, len(masks))
    source_values = [
        [[Fraction(*component) for component in row]
         for row in column]
        for column in guided_report["combined_values"]
    ]
    flat = lambda column: [value for row in column for value in row]
    null_rank = row_rank([flat(column) for column in null_values])[0]
    joined_rank = row_rank([flat(column) for column in null_values + source_values])[0]
    report = {
        "schema": "direct-splitting-fourform330-theta12-j6-j4scalar-nullspace-v1",
        "passed": True,
        "selected_target_masks": masks,
        "correction_null_dimension": 82,
        "correction_null_active_labels": active_labels,
        "correction_null_active_supports": [len(vector) for vector in vectors],
        "selected_null_rank": null_rank,
        "selected_null_plus_five_source_rank": joined_rank,
        "selected_source_quotient_rank": joined_rank - null_rank,
        "null_values": [[[pair(value) for value in row] for row in column]
                        for column in null_values],
        "source_values": guided_report["combined_values"],
        "bindings": {str(path.relative_to(ROOT)): digest(path) for path in
                     (guided_path, null_path, basis_path, preflight_path,
                      pair_path, batch.W, batch.PHASE)},
        "boundary": (
            "Sixteen selected j6 target masks and one W320 covector difference, "
            "modulo all 82 prior j0..5 correction-null directions. It is a "
            "necessary selected-row quotient only, not the full j6 target "
            "or a complete first-lift result."
        ),
    }
    output = BASE / "theta12_j6_j4scalar_nullspace_expanded_v1.json"
    output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output), "null_rank": null_rank,
                      "joined_rank": joined_rank,
                      "quotient_rank": joined_rank-null_rank}))


if __name__ == "__main__":
    main()
