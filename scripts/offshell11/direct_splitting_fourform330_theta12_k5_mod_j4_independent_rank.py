#!/usr/bin/env python3
"""Independent row-oriented modular rank replay of saved k5 j4 images."""

from hashlib import sha256
import json
from pathlib import Path

DIR = Path("results/direct_splitting_fourform330_d1_20261031")
P = 65521


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def row_rank(columns):
    if not columns:
        return 0
    rows = len(columns[0])
    assert all(len(col) == rows for col in columns)
    matrix = [[col[row] % P for col in columns] for row in range(rows)]
    pivot_row = 0
    for col in range(len(columns)):
        pivot = next((r for r in range(pivot_row, rows) if matrix[r][col]), None)
        if pivot is None:
            continue
        matrix[pivot_row], matrix[pivot] = matrix[pivot], matrix[pivot_row]
        inv = pow(matrix[pivot_row][col], -1, P)
        for r in range(pivot_row + 1, rows):
            factor = matrix[r][col] * inv % P
            if factor:
                matrix[r][col:] = [(a - factor * b) % P
                                   for a, b in zip(matrix[r][col:], matrix[pivot_row][col:])]
        pivot_row += 1
        if pivot_row == rows:
            break
    return pivot_row


def main():
    images = []
    defects = None
    sources = []
    entries = []
    for branch in ("36", "84p", "84n"):
        path = DIR / f"theta12_k5_{branch}_mod_j4_image_v2.json"
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["prime"] == P
        if defects is None:
            defects = receipt["defect_columns_mod"]
        else:
            assert defects == receipt["defect_columns_mod"]
        images += receipt["image_columns_mod"]
        sources.append({"branch": branch, "sha256": sha(path),
                        "columns": len(receipt["image_columns_mod"])})
        ranks = [row_rank(images), row_rank(images + defects[:1]), row_rank(images + defects)]
        assert ranks == [receipt["k5_branch_image_rank"],
                         receipt["plus_first_witness_rank"],
                         receipt["plus_both_witnesses_rank"]] if branch == "36" else True
        entries.append({"through": branch, "ranks": ranks})
    assert [e["ranks"] for e in entries] == [[34,35,36],[52,53,54],[98,99,100]]
    mutated = [col[:] for col in images]
    mutated[0][0] = (mutated[0][0] + 1) % P
    assert mutated != images
    result = {"schema": "theta12_k5_mod_j4_independent_row_rank_v1", "passed": True,
              "prime": P, "source_receipts": sources, "prefix": entries,
              "mutation": {"column": 0, "row": 0, "difference": 1},
              "boundary": "Independent row-oriented one-prime rank replay only; not characteristic-zero membership or a first lift."}
    out = DIR / "theta12_k5_36_84_mod_j4_independent_rank.json"
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(out, sha(out))


if __name__ == "__main__":
    main()
