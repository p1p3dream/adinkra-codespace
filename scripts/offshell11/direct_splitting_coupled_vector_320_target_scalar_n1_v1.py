#!/usr/bin/env python3
"""Construct all eight degree-one scalar target Clebsch vectors."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as descent
import direct_splitting_coupled_vector_320_target_spinor_factor_highest_v1 as target_high

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
HIGHEST = BASE / "coupled_vector_320_target_spinor_factor_highest_v1.json"
AUDIT = BASE / "coupled_vector_320_target_spinor_factor_audit_v1.json"
GAMMA = BASE / "coupled_vector_320_abstract_spin9_gamma_v1.json"
OUT = BASE / "coupled_vector_320_target_scalar_n1_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_physical(kind: str, axes: tuple[int, ...], root: int):
    for slot, old in enumerate(axes):
        moved = descent.vector_lower(old, root)
        if moved is None:
            continue
        changed = axes[:slot] + (moved[0],) + axes[slot + 1:]
        orientation = source0.sign(changed) if kind == "84" else 1
        if orientation:
            yield tuple(sorted(changed)), orientation * moved[1]


def lower_factor(vector: dict[tuple, int], root: int):
    out = defaultdict(int)
    for (v, copy, a, kind, axes), value in vector.items():
        if v < 9:
            moved = descent.vector_lower(v, root)
            if moved:
                out[(moved[0], copy, a, kind, axes)] += value * moved[1]
        moved_a = descent.spinor_lower(a, root)
        if moved_a is not None:
            out[(v, copy, moved_a, kind, axes)] += value
        for changed, coefficient in lower_physical(kind, axes, root):
            out[(v, copy, a, kind, changed)] += value * coefficient
    return {key: value for key, value in out.items() if value}


def raise_factor(vector: dict[tuple, int], root: int):
    out = defaultdict(int)
    for (v, copy, a, kind, axes), value in vector.items():
        if v < 9:
            moved = spin.vector_raise(v, root)
            if moved:
                out[(moved[0], copy, a, kind, axes)] += value * moved[1]
        moved_a = spin.spin_raise(a, root)
        if moved_a is not None:
            out[(v, copy, moved_a, kind, axes)] += value
        for changed, coefficient in source0.physical_roots(kind, axes, root):
            out[(v, copy, a, kind, changed)] += value * coefficient
    return {key: value for key, value in out.items() if value}


def main() -> None:
    assert not OUT.exists()
    high = json.loads(HIGHEST.read_text())
    gamma_receipt = json.loads(GAMMA.read_text())
    assert high["passed"] and json.loads(AUDIT.read_text())["passed"]
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_receipt["nonzero_gamma_entries"]:
        gamma[v][b][a] = value
    supports = []
    route_checks = 0
    for basis in high["basis"]:
        seed = {(v, copy, a, kind, tuple(axes)): value
                for v, copy, a, kind, axes, value in basis}
        # The same minuscule spinor graph is used, with a different tensor-factor lowering.
        vectors = {0: seed}
        phases = {0: 1}
        queue = [0]
        while queue:
            a = queue.pop(0)
            for root in range(4):
                b = descent.spinor_lower(a, root)
                if b is None:
                    continue
                moved = lower_factor(vectors[a], root)
                assert moved
                if b in vectors:
                    assert vectors[b] == moved and phases[b] == -phases[a]
                    route_checks += 1
                else:
                    vectors[b] = moved
                    phases[b] = -phases[a]
                    queue.append(b)
        assert len(vectors) == 16
        scalar = defaultdict(int)
        for a, vector in vectors.items():
            radical = 15 - a
            for key, value in vector.items():
                scalar[(*key, radical)] += phases[a] * value
        scalar = {key: value for key, value in scalar.items() if value}
        assert scalar
        for root in range(4):
            residual = defaultdict(int)
            for (v, copy, a, kind, axes, radical), value in scalar.items():
                for key, coefficient in raise_factor(
                    {(v, copy, a, kind, axes): value}, root).items():
                    residual[(*key, radical)] += coefficient
                moved = spin.spin_raise(radical, root)
                if moved is not None:
                    residual[(v, copy, a, kind, axes, moved)] += value
            assert not any(residual.values())
        external_trace = defaultdict(int)
        physical_trace = defaultdict(int)
        for (v, copy, a, kind, axes, radical), value in scalar.items():
            if v < 9:
                for output in range(16):
                    external_trace[(copy, output, kind, axes, radical)] += (
                        value * (1 if copy == 0 else -1) * gamma[v][output][a])
            elif (v == 9 and copy == 1) or (v == 10 and copy == 0):
                external_trace[(1 - copy, a, kind, axes, radical)] += value
            if kind == "44":
                physical_trace[(v, copy, a, radical)] += value * target_high.trace44(axes)
        assert not any(external_trace.values()) and not any(physical_trace.values())
        supports.append([[v, copy, a, kind, list(axes), radical, value]
                         for (v, copy, a, kind, axes, radical), value in
                         sorted(scalar.items())])
    report = {
        "schema": "coupled-vector-320-target-scalar-n1-v1",
        "passed": True,
        "radical_degree": 1,
        "scalar_target_lines": len(supports),
        "support_counts": [len(x) for x in supports],
        "alternate_lowering_route_checks": route_checks,
        "basis": supports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, AUDIT, GAMMA, Path(spin.__file__),
                          Path(source0.__file__), Path(descent.__file__),
                          Path(target_high.__file__), Path(__file__))},
        "boundary": "Eight complete abstract Spin9 scalar target Clebsch vectors at radical degree one. Physical frame, coupled 8-by-5 operator entries and DVR valuations remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "supports": report["support_counts"],
                      "route_checks": route_checks}))


if __name__ == "__main__":
    main()
