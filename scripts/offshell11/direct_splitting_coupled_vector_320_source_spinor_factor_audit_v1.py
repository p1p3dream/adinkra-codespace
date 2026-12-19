#!/usr/bin/env python3
"""Independent direct raising and gamma-trace audit of five source spinor lines."""

from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
BASIS = BASE / "coupled_vector_320_source_spinor_factor_highest_v1.json"
GAMMA = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"
OUT = BASE / "coupled_vector_320_source_spinor_factor_audit_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(terms, gamma):
    raised = [defaultdict(int) for _ in range(4)]
    traced = defaultdict(int)
    actions = 0
    for kind, raw_axes, v, a, value in terms:
        axes = tuple(raw_axes)
        assert tuple(source0.weight(axes)[i] + spin.vw(v)[i] + spin.sw(a)[i]
                     for i in range(4)) == spin.sw(0)
        for root in range(4):
            for next_axes, coefficient in source0.external_roots(kind, axes, root):
                raised[root][(kind, next_axes, v, a)] += value * coefficient
                actions += 1
            next_vector = spin.vector_raise(v, root)
            if next_vector:
                raised[root][(kind, axes, next_vector[0], a)] += value * next_vector[1]
                actions += 1
            next_spinor = spin.spin_raise(a, root)
            if next_spinor is not None:
                raised[root][(kind, axes, v, next_spinor)] += value
                actions += 1
        for output in range(16):
            coefficient = gamma[v][output][a]
            if coefficient:
                traced[(kind, axes, output)] += value * coefficient
                actions += 1
    assert all(not any(x.values()) for x in raised)
    assert not any(traced.values())
    assert math.gcd(*(abs(term[-1]) for term in terms)) == 1
    return actions


def main() -> None:
    assert not OUT.exists()
    basis = json.loads(BASIS.read_text())
    gamma_receipt = json.loads(GAMMA.read_text())
    assert basis["passed"] and gamma_receipt["passed"]
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_receipt["nonzero_gamma_entries"]:
        gamma[v][b][a] = value
    actions = sum(check(terms, gamma) for terms in basis["basis"])
    mutant = [list(term) for term in basis["basis"][0]]
    mutant[0][-1] += 1
    rejected = False
    try:
        check(mutant, gamma)
    except AssertionError:
        rejected = True
    assert rejected
    report = {
        "schema": "coupled-vector-320-source-spinor-factor-audit-v1",
        "passed": True,
        "highest_lines_checked": len(basis["basis"]),
        "total_support_terms": sum(len(terms) for terms in basis["basis"]),
        "nonzero_direct_action_contributions": actions,
        "single_coefficient_mutation_rejected": rejected,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (BASIS, GAMMA, Path(spin.__file__),
                          Path(source0.__file__), Path(__file__))},
        "boundary": "Independent direct highest-weight, primitive and gamma-trace replay of the five source spinor factor lines. Radical spinor pairing, target factor, coupled map and DVR remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "lines": report["highest_lines_checked"], "actions": actions}))


if __name__ == "__main__":
    main()
