#!/usr/bin/env python3
"""Independent sparse replay of all radical exterior highest vectors."""

from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_theta6_highest import sign

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
FACTOR = BASE / "coupled_vector_320_morita_factorized_scalar_v1.json"
INPUTS = [BASE / f"coupled_vector_320_radical_highest_k{k}_v1.json"
          for k in range(17)]
OUT = BASE / "coupled_vector_320_radical_highest_audit_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    assert not OUT.exists()
    factor = json.loads(FACTOR.read_text())
    assert factor["passed"]
    irrep_instances = 0
    nonzero_terms = 0
    mutation_cases = 0
    raising_contributions = 0
    for degree, path in enumerate(INPUTS):
        receipt = json.loads(path.read_text())
        assert receipt["passed"] and receipt["radical_degree"] == degree
        expected = {tuple(row[:4]) for row in factor["by_radical_degree"][degree]["radical_irreps"]}
        actual = {tuple(row["highest_weight"]) for row in receipt["irreps"]}
        assert actual == expected and receipt["irrep_count"] == len(expected)
        for record in receipt["irreps"]:
            highest = tuple(record["highest_weight"])
            basis = [(tuple(indices), int(value)) for indices, value in record["basis_support"]]
            assert basis and math.gcd(*(value for _, value in basis)) == 1
            assert len(basis) <= record["weight_columns"]
            residual = defaultdict(int)
            for indices, value in basis:
                assert len(indices) == degree and tuple(sorted(indices)) == indices
                assert tuple(sum(spin.sw(i)[a] for i in indices)
                             for a in range(4)) == highest
                for root in range(4):
                    for slot, old in enumerate(indices):
                        moved = spin.spin_raise(old, root)
                        if moved is None:
                            continue
                        changed = indices[:slot] + (moved,) + indices[slot + 1:]
                        orientation = sign(changed)
                        if orientation:
                            residual[root, tuple(sorted(changed))] += value * orientation
                            raising_contributions += 1
            assert all(value == 0 for value in residual.values())
            irrep_instances += 1
            nonzero_terms += len(basis)
            mutation_cases += int(record["mutation_detected"])
    assert (irrep_instances, nonzero_terms) == (78, 1403)
    assert mutation_cases >= 1
    report = {
        "schema": "coupled-vector-320-radical-highest-audit-v1",
        "passed": True,
        "degrees": 17,
        "irrep_instances": irrep_instances,
        "basis_nonzero_terms": nonzero_terms,
        "direct_raising_contributions": raising_contributions,
        "producer_mutation_cases": mutation_cases,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (FACTOR, *INPUTS, Path(spin.__file__),
                                      Path(sign.__code__.co_filename).resolve(), Path(__file__))},
        "boundary": "Independent sparse weight and raising replay of abstract radical highest vectors. External-physical Clebsch vectors, coupled entries, and image lattice remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "irrep_instances": irrep_instances,
                      "basis_nonzero_terms": nonzero_terms,
                      "raising_contributions": raising_contributions}))


if __name__ == "__main__":
    main()
