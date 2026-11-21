#!/usr/bin/env python3
"""Direct full-vector replay of degree-one source and target scalar invariants."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "coupled_vector_320_source_scalar_n1_v1.json"
TARGET = BASE / "coupled_vector_320_target_scalar_n1_v1.json"
GAMMA = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"
OUT = BASE / "coupled_vector_320_scalar_n1_independent_audit_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_source(terms, gamma):
    roots = [defaultdict(int) for _ in range(4)]
    trace = defaultdict(int)
    actions = 0
    for kind, raw_axes, v, a, radical, coefficient in terms:
        axes = tuple(raw_axes)
        assert tuple(source0.weight(axes)[i] + spin.vw(v)[i] +
                     spin.sw(a)[i] + spin.sw(radical)[i] for i in range(4)) == (0, 0, 0, 0)
        for root in range(4):
            for moved, value in source0.external_roots(kind, axes, root):
                roots[root][(kind, moved, v, a, radical)] += coefficient * value
                actions += 1
            moved = spin.vector_raise(v, root)
            if moved:
                roots[root][(kind, axes, moved[0], a, radical)] += coefficient * moved[1]
                actions += 1
            moved_a = spin.spin_raise(a, root)
            if moved_a is not None:
                roots[root][(kind, axes, v, moved_a, radical)] += coefficient
                actions += 1
            moved_r = spin.spin_raise(radical, root)
            if moved_r is not None:
                roots[root][(kind, axes, v, a, moved_r)] += coefficient
                actions += 1
        for output in range(16):
            value = gamma[v][output][a]
            if value:
                trace[(kind, axes, output, radical)] += coefficient * value
                actions += 1
    assert all(not any(x.values()) for x in roots) and not any(trace.values())
    return actions


def check_target(terms, gamma):
    roots = [defaultdict(int) for _ in range(4)]
    ext_trace = defaultdict(int)
    phys_trace = defaultdict(int)
    actions = 0
    for v, copy, a, kind, raw_axes, radical, coefficient in terms:
        axes = tuple(raw_axes)
        assert tuple((spin.vw(v)[i] if v < 9 else 0) + spin.sw(a)[i] +
                     source0.weight(axes)[i] + spin.sw(radical)[i]
                     for i in range(4)) == (0, 0, 0, 0)
        for root in range(4):
            if v < 9:
                moved = spin.vector_raise(v, root)
                if moved:
                    roots[root][(moved[0], copy, a, kind, axes, radical)] += coefficient * moved[1]
                    actions += 1
            moved_a = spin.spin_raise(a, root)
            if moved_a is not None:
                roots[root][(v, copy, moved_a, kind, axes, radical)] += coefficient
                actions += 1
            for moved, value in source0.physical_roots(kind, axes, root):
                roots[root][(v, copy, a, kind, moved, radical)] += coefficient * value
                actions += 1
            moved_r = spin.spin_raise(radical, root)
            if moved_r is not None:
                roots[root][(v, copy, a, kind, axes, moved_r)] += coefficient
                actions += 1
        if v < 9:
            for output in range(16):
                value = (1 if copy == 0 else -1) * gamma[v][output][a]
                if value:
                    ext_trace[(copy, output, kind, axes, radical)] += coefficient * value
                    actions += 1
        elif (v == 9 and copy == 1) or (v == 10 and copy == 0):
            ext_trace[(1 - copy, a, kind, axes, radical)] += coefficient
            actions += 1
        if kind == "44":
            value = 2 if axes == (4, 4) else 1 if sum(axes) == 8 else 0
            if value:
                phys_trace[(v, copy, a, radical)] += coefficient * value
                actions += 1
    assert all(not any(x.values()) for x in roots)
    assert not any(ext_trace.values()) and not any(phys_trace.values())
    return actions


def main() -> None:
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    target = json.loads(TARGET.read_text())
    gamma_receipt = json.loads(GAMMA.read_text())
    assert source["passed"] and target["passed"] and gamma_receipt["passed"]
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_receipt["nonzero_gamma_entries"]:
        gamma[v][b][a] = value
    source_actions = sum(check_source(terms, gamma) for terms in source["basis"])
    target_actions = sum(check_target(terms, gamma) for terms in target["basis"])
    bad_source = [list(term) for term in source["basis"][0]]
    bad_source[0][-1] += 1
    bad_target = [list(term) for term in target["basis"][0]]
    bad_target[0][-1] += 1
    rejected = []
    for function, bad in ((check_source, bad_source), (check_target, bad_target)):
        try:
            function(bad, gamma)
        except AssertionError:
            rejected.append(True)
    assert len(rejected) == 2
    report = {
        "schema": "coupled-vector-320-scalar-n1-independent-audit-v1",
        "passed": True,
        "source_scalar_lines": len(source["basis"]),
        "target_scalar_lines": len(target["basis"]),
        "source_support_terms": sum(len(x) for x in source["basis"]),
        "target_support_terms": sum(len(x) for x in target["basis"]),
        "direct_source_action_contributions": source_actions,
        "direct_target_action_contributions": target_actions,
        "both_single_coefficient_mutations_rejected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (SOURCE, TARGET, GAMMA, Path(spin.__file__),
                          Path(source0.__file__), Path(__file__))},
        "boundary": "Independent full-vector direct weight, raising and trace replay of all 13 degree-one scalar basis lines. The coupled operator block and DVR valuations are not tested.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "source_actions": source_actions, "target_actions": target_actions}))


if __name__ == "__main__":
    main()
