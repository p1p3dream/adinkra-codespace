#!/usr/bin/env python3
"""Convert raw even-factor null vectors to abstract source-highest coefficients."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
AUDIT = BASE / "coupled_vector_320_fk_lowdegree_rank_audit_v2.json"
HIGHEST = {
    2: BASE / "coupled_vector_320_even_factor_36_84_highest_v1.json",
    4: BASE / "coupled_vector_320_even_factor_degree4_highest_v1.json",
}
OUT = BASE / "coupled_vector_320_fk_even_kernel_normalization_v1.json"
DENOMINATOR = {("form", "44"): 64, ("form", "84"): 128,
               ("vector", "44"): 8, ("vector", "84"): 16}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primitive(values: list[int]) -> list[int]:
    common = math.gcd(*values)
    result = [value // common for value in values]
    if next(value for value in result if value) < 0:
        result = [-value for value in result]
    return result


def main() -> None:
    assert not OUT.exists()
    audit = json.loads(AUDIT.read_text())
    assert audit["passed"]
    by_label = {record["label"]: record for record in audit["blocks"]}
    output = []
    for degree, path in HIGHEST.items():
        highest = json.loads(path.read_text())
        assert highest["passed"]
        for block in highest["source"]:
            weight = block["weight_doubled"]
            label = f"degree{degree}_{weight}"
            record = by_label[label]
            column_denominators = []
            for line in block["basis"]:
                kinds = {(term[0], term[2]) for term in line}
                assert len(kinds) == 1
                column_denominators.append(DENOMINATOR[next(iter(kinds))])
            abstract = [primitive([value * denominator
                                   for value, denominator in
                                   zip(vector, column_denominators)])
                        for vector in record["primitive_kernel_basis"]]
            assert len(abstract) == record["kernel_dimension"]
            output.append({"radical_degree": degree, "weight_doubled": weight,
                           "source_column_denominators": column_denominators,
                           "raw_kernel_basis": record["primitive_kernel_basis"],
                           "abstract_highest_kernel_basis": abstract})
    assert sum(len(x["abstract_highest_kernel_basis"]) for x in output) == 7
    report = {
        "schema": "coupled-vector-320-fk-even-kernel-normalization-v1",
        "passed": True,
        "blocks": output,
        "total_degree2_and_degree4_even_factor_kernel_lines": 7,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (AUDIT, *HIGHEST.values(), Path(__file__))},
        "boundary": "Converts the seven degree-two/four raw coefficient null vectors to abstract source-highest coefficient vectors by the per-column physical frame denominators. These are still only special-fiber active-factor kernels; radical off-diagonal arrows and regular-DVR lifts remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "abstract_kernels": [x["abstract_highest_kernel_basis"]
                                           for x in output]}))


if __name__ == "__main__":
    main()
