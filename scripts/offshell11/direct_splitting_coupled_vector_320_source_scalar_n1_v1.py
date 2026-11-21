#!/usr/bin/env python3
"""Construct all five degree-one scalar source Clebsch vectors by spinor descent."""

from __future__ import annotations

import hashlib
import json
from collections import defaultdict, deque
from pathlib import Path

import p06_grade24_h3_type768_highest_gate as spin
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
HIGHEST = BASE / "coupled_vector_320_source_spinor_factor_highest_v1.json"
AUDIT = BASE / "coupled_vector_320_source_spinor_factor_audit_v1.json"
OUT = BASE / "coupled_vector_320_source_scalar_n1_v1.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spinor_lower(a: int, root: int) -> int | None:
    matches = [b for b in range(16) if spin.spin_raise(b, root) == a]
    assert len(matches) <= 1
    return matches[0] if matches else None


def vector_lower(v: int, root: int):
    if root < 3:
        if v == root:
            return root + 1, 1
        if v == 7 - root:
            return 8 - root, -1
        return None
    if v == 3:
        return 4, 1
    if v == 4:
        return 5, -2
    return None


def move_axes(kind: str, axes: tuple[int, ...], root: int):
    for slot, old in enumerate(axes):
        if old >= 9:
            continue
        moved = vector_lower(old, root)
        if moved is None:
            continue
        changed = axes[:slot] + (moved[0],) + axes[slot + 1:]
        orientation = source0.sign(changed) if kind == "form" else 1
        if orientation:
            yield tuple(sorted(changed)), orientation * moved[1]


def lower_factor(vector: dict[tuple, int], root: int):
    out = defaultdict(int)
    for (kind, axes, v, a), value in vector.items():
        for changed, coefficient in move_axes(kind, axes, root):
            out[(kind, changed, v, a)] += value * coefficient
        moved = vector_lower(v, root)
        if moved:
            out[(kind, axes, moved[0], a)] += value * moved[1]
        moved_a = spinor_lower(a, root)
        if moved_a is not None:
            out[(kind, axes, v, moved_a)] += value
    return {key: value for key, value in out.items() if value}


def raise_factor(vector: dict[tuple, int], root: int):
    out = defaultdict(int)
    for (kind, axes, v, a), value in vector.items():
        for changed, coefficient in source0.external_roots(kind, axes, root):
            out[(kind, changed, v, a)] += value * coefficient
        moved = spin.vector_raise(v, root)
        if moved:
            out[(kind, axes, moved[0], a)] += value * moved[1]
        moved_a = spin.spin_raise(a, root)
        if moved_a is not None:
            out[(kind, axes, v, moved_a)] += value
    return {key: value for key, value in out.items() if value}


def descendants(highest: dict[tuple, int]):
    vectors = {0: highest}
    phases = {0: 1}
    queue = deque([0])
    route_checks = 0
    while queue:
        a = queue.popleft()
        for root in range(4):
            b = spinor_lower(a, root)
            if b is None:
                continue
            moved = lower_factor(vectors[a], root)
            assert moved
            if b in vectors:
                assert vectors[b] == moved, (a, b, root)
                assert phases[b] == -phases[a]
                route_checks += 1
            else:
                vectors[b] = moved
                phases[b] = -phases[a]
                queue.append(b)
    assert len(vectors) == len(phases) == 16
    for a, vector in vectors.items():
        assert all(tuple(source0.weight(axes)[i] + spin.vw(v)[i] +
                         spin.sw(s)[i] for i in range(4)) == spin.sw(a)
                   for kind, axes, v, s in vector)
    return vectors, phases, route_checks


def main() -> None:
    assert not OUT.exists()
    high = json.loads(HIGHEST.read_text())
    assert high["passed"] and json.loads(AUDIT.read_text())["passed"]
    supports = []
    route_checks = 0
    for basis in high["basis"]:
        seed = {(kind, tuple(axes), v, a): value for kind, axes, v, a, value in basis}
        vectors, phases, checked = descendants(seed)
        route_checks += checked
        scalar = defaultdict(int)
        for a, vector in vectors.items():
            radical = 15 - a
            for key, value in vector.items():
                scalar[(*key, radical)] += phases[a] * value
        scalar = {key: value for key, value in scalar.items() if value}
        assert scalar
        assert all(tuple(source0.weight(axes)[i] + spin.vw(v)[i] +
                         spin.sw(a)[i] + spin.sw(radical)[i] for i in range(4)) ==
                   (0, 0, 0, 0)
                   for kind, axes, v, a, radical in scalar)
        for root in range(4):
            residual = defaultdict(int)
            for (kind, axes, v, a, radical), value in scalar.items():
                for key, coefficient in raise_factor({(kind, axes, v, a): value}, root).items():
                    residual[(*key, radical)] += coefficient
                moved = spin.spin_raise(radical, root)
                if moved is not None:
                    residual[(kind, axes, v, a, moved)] += value
            assert not any(residual.values()), root
        supports.append([[kind, list(axes), v, a, radical, value]
                         for (kind, axes, v, a, radical), value in sorted(scalar.items())])
    report = {
        "schema": "coupled-vector-320-source-scalar-n1-v1",
        "passed": True,
        "radical_degree": 1,
        "scalar_source_lines": len(supports),
        "support_counts": [len(x) for x in supports],
        "alternate_lowering_route_checks": route_checks,
        "basis": supports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, AUDIT, Path(spin.__file__),
                          Path(source0.__file__), Path(__file__))},
        "boundary": "Five complete abstract Spin9 scalar source Clebsch vectors at radical degree one. Physical-frame join, target scalar vectors, coupled operator entries and DVR valuations remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "supports": report["support_counts"],
                      "route_checks": route_checks}))


if __name__ == "__main__":
    main()
