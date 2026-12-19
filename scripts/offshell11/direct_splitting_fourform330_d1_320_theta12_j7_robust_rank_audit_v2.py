#!/usr/bin/env python3
"""Recheck the three bounded j7 rank receipts by row-oriented exact elimination."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rank(columns):
    rows = [list(row) for row in zip(*columns)]
    pivot_row = 0
    for col in range(len(columns)):
        candidate = next((row for row in range(pivot_row, len(rows))
                          if rows[row][col]), None)
        if candidate is None:
            continue
        rows[pivot_row], rows[candidate] = rows[candidate], rows[pivot_row]
        head = rows[pivot_row][col]
        for j in range(col, len(columns)):
            rows[pivot_row][j] /= head
        for row in range(pivot_row + 1, len(rows)):
            factor = rows[row][col]
            if factor:
                for j in range(col, len(columns)):
                    rows[row][j] -= factor * rows[pivot_row][j]
        pivot_row += 1
        if pivot_row == len(rows):
            break
    return pivot_row


def main():
    result = {}
    bindings = {}
    for suffix, prefix, nmask in (("12", "", 12),
                                  ("27", "8p_", 27),
                                  ("44", "12p_", 44)):
        names = [f"theta12_j7_j5scalar_{prefix}source_copy00_02_v1.json"]
        names += [f"theta12_j7_j5scalar_{prefix}correction_copy{start:02d}_{min(8, 47-start):02d}_v1.json"
                  for start in range(0, 47, 8)]
        names += [f"theta12_j7_j5scalar_selected_rank_{prefix}v1.json"
                  if prefix else "theta12_j7_j5scalar_selected_rank_v1.json"]
        items = []
        for name in names:
            path = BASE / name
            bindings[str(path.relative_to(ROOT))] = digest(path)
            item = json.loads(path.read_text())
            assert item["passed"]
            items.append(item)
        source, *rest = items
        old = rest[-1]
        correction = rest[:-1]
        assert len(source["target_masks"]) == nmask
        assert all(item["target_masks"] == source["target_masks"]
                   for item in correction)
        parse = lambda col: [Fraction(*entry) for row in col for entry in row]
        source_cols = [parse(col) for col in source["responses"]]
        correction_cols = [parse(col) for item in correction
                           for col in item["responses"]]
        assert len(source_cols) == 2 and len(correction_cols) == 47
        cr = rank(correction_cols)
        ar = rank(correction_cols + source_cols)
        assert (cr, ar) == (old["correction_rank"],
                            old["correction_plus_two_source_rank"])
        result[suffix] = {"physical_masks": nmask,
                          "real_imag_rows": 2*nmask,
                          "correction_rank": cr,
                          "augmented_rank": ar,
                          "source_quotient_rank": ar-cr}
    audit = {"schema": "direct-splitting-fourform330-theta12-j7-robust-rank-audit-v2",
             "passed": True, "rank_method": "row-oriented Fraction Gaussian elimination",
             "results": result, "bindings": bindings,
             "boundary": "Only the three displayed selected j7 masks and two fixed source responses. The rank helper in v1 was order-sensitive in general, but these numerical ranks are exact. No whole source-space or completed lift claim."}
    output = BASE / "theta12_j7_robust_rank_audit_v2.json"
    output.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(output.relative_to(ROOT)),
                      "sha256": digest(output), "results": result}))


if __name__ == "__main__":
    main()
