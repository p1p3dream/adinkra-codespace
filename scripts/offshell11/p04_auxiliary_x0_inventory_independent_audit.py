#!/usr/bin/env python3
"""Exact B5 inventory for degree-zero old-vector-spinor auxiliary maps."""

from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_p04_auxiliary_x0_inventory_20261031.json"


def dimension(label: tuple[int, ...]) -> int:
    """Weyl dimension formula for Spin(11), in B5 Dynkin labels."""
    assert len(label) == 5 and all(a >= 0 for a in label)
    rho = [Fraction(9 - 2 * i, 2) for i in range(5)]
    highest = [sum(label[i:4]) + Fraction(label[4], 2) for i in range(5)]
    shifted = [highest[i] + rho[i] for i in range(5)]
    value = Fraction(1)
    for i in range(5):
        value *= shifted[i] / rho[i]
        for j in range(i + 1, 5):
            value *= ((shifted[i] ** 2 - shifted[j] ** 2) /
                      (rho[i] ** 2 - rho[j] ** 2))
    assert value.denominator == 1
    return value.numerator


def main() -> None:
    labels = {
        "scalar": (0, 0, 0, 0, 0),
        "form1": (1, 0, 0, 0, 0),
        "form2": (0, 1, 0, 0, 0),
        "form3": (0, 0, 1, 0, 0),
        "form4": (0, 0, 0, 1, 0),
        "form5": (0, 0, 0, 0, 2),
        "hook1": (2, 0, 0, 0, 0),
        "hook2": (1, 1, 0, 0, 0),
        "hook3": (1, 0, 1, 0, 0),
        "hook4": (1, 0, 0, 1, 0),
        "hook5": (1, 0, 0, 0, 2),
    }
    expected = [1, 11, 55, 165, 330, 462, 65, 429, 1430, 3003, 4290]
    assert [dimension(label) for label in labels.values()] == expected
    # V tensor Lambda^k V = Lambda^(k-1) V + Lambda^(k+1) V + H_k.
    # In eleven dimensions Lambda^6 V is dual to Lambda^5 V.
    decomposition = {
        0: ["form1"],
        1: ["scalar", "form2", "hook1"],
        2: ["form1", "form3", "hook2"],
        3: ["form2", "form4", "hook3"],
        4: ["form3", "form5", "hook4"],
        5: ["form4", "form5", "hook5"],
    }
    counts = {name: sum(name in summands for summands in decomposition.values())
              for name in labels}
    assert len(counts) == 11
    checks = []
    for k, names in decomposition.items():
        rhs = sum(dimension(labels[name]) for name in names)
        lhs = 11 * comb(11, k)
        assert lhs == rhs
        checks.append({"k": k, "source_dimension": lhs,
                       "decomposition": names, "sum_dimension": rhs})
    assert sum(row["source_dimension"] for row in checks) == 11 * sum(comb(11, k) for k in range(6))
    receipt = {
        "schema": "p04-auxiliary-x0-inventory-independent-audit-v1",
        "passed": True,
        "assumption": "The old bosonic carrier is V tensor S, and the charge-spinor contraction gives S tensor S = direct sum of Lambda^k V for k=0..5.",
        "group": "Spin(11), type B5",
        "irreducibles": [{"name": name, "dynkin_label": list(label),
                          "dimension": dimension(label), "multiplicity": counts[name]}
                         for name, label in labels.items()],
        "degree_by_degree": checks,
        "distinct_irreducibles": 11,
        "scope": "Complete representation inventory for constant degree-zero X maps only. It does not compute degree-one Y maps, their compositions, gauge descent, or arbitrary auxiliary architectures.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, sort_keys=True, indent=2) + "\n")
    print(OUT)
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
