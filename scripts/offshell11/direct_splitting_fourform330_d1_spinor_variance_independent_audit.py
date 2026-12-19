#!/usr/bin/env python3
"""Independent Spin9 variance check for four-form projected-D sources."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_highest_gate as abstract
import p06_grade24_h3_type768_physical_source as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT = Path(__file__).resolve().parents[2]
DIR = ROOT / "results/direct_splitting_fourform330_d1_20261031"
OUT = DIR / "spinor_variance_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sign(values):
    if len(set(values)) != len(values):
        return 0
    return -1 if sum(values[i] > values[j] for i in range(len(values))
                     for j in range(i + 1, len(values))) & 1 else 1


def lie_action(source, spin_matrix, vector_matrix):
    residual = defaultdict(complex)
    for (form, mask), coefficient in source.items():
        bits = tuple(i for i in range(32) if mask >> i & 1)
        for slot, a in enumerate(bits):
            for b in np.flatnonzero(spin_matrix[:, a]):
                if b in bits and b != a:
                    continue
                changed = list(bits)
                changed[slot] = int(b)
                residual[(form, mask ^ (1 << a) ^ (1 << int(b)))] += (
                    coefficient * spin_matrix[b, a] * sign(changed))
        for slot, a in enumerate(form):
            if a < 2:
                continue
            for b in range(2, 11):
                if b in form or not vector_matrix[b - 2, a - 2]:
                    continue
                changed = list(form)
                changed[slot] = b
                residual[(tuple(sorted(changed)), mask)] += (
                    coefficient * vector_matrix[b - 2, a - 2] * sign(changed))
    return {key: value for key, value in residual.items() if value}


def main():
    g, c, h = scalar.frame()
    phases = json.loads(abstract.OUT.read_text())["abstract_spinor_phase_from_physical"]
    dual = charge.charge_dual()
    original = old.spinor_maps(g, c, phases, dual)
    r = np.zeros((32, 16), dtype=complex)
    a = np.zeros((32, 16), dtype=complex)
    for j, (index, value) in enumerate(original[0]):
        r[index, j] = complex(*value)
    for j, (index, value) in enumerate(original[1]):
        a[index, j] = complex(*value)
    roots = []
    sigma = {0: 1}
    for root in range(4):
        e = np.zeros((16, 16), dtype=np.int64)
        for i in range(16):
            moved = abstract.spin_raise(i, root)
            if moved is not None:
                e[moved, i] = 1
        roots.append(e)
    changed = True
    while changed:
        changed = False
        for e in roots:
            for i in range(16):
                hits = np.flatnonzero(e[:, i])
                if not len(hits):
                    continue
                j = int(hits[0])
                if i in sigma and j not in sigma:
                    sigma[j] = -sigma[i]
                    changed = True
                if j in sigma and i not in sigma:
                    sigma[i] = -sigma[j]
                    changed = True
    assert len(sigma) == 16
    jmat = np.zeros((16, 16), dtype=np.int64)
    for i, value in sigma.items():
        jmat[i, 15 - i] = value
    assert all(not np.any(e.T @ jmat + jmat @ e) for e in roots)

    vec = np.zeros((9, 9), dtype=complex)
    for i in range(9):
        for index, value in physical.vector_numerators(i):
            vec[index, i] = value
    new_r, new_a = r @ jmat, a @ jmat
    checks = []
    for root, e in enumerate(roots):
        ev = np.zeros((9, 9), dtype=complex)
        for i in range(9):
            moved = abstract.vector_raise(i, root)
            if moved is not None:
                ev[moved[0], i] = moved[1]
        k = vec @ ev @ np.linalg.inv(vec)
        assert not np.any(k + k.T)
        s = sum((0.5 * k[i, j] * h[i] @ h[j]
                 for i in range(9) for j in range(i + 1, 9) if k[i, j]),
                np.zeros((32, 32), dtype=complex))
        assert not np.any(r.conj().T @ s @ r + e.T)
        assert not np.any(a.conj().T @ s @ a + e.T)
        assert not np.any(new_r.conj().T @ s @ new_r - e)
        assert not np.any(new_a.conj().T @ s @ new_a - e)
        checks.append((s, k))

    corrected = []
    for transform in (new_r, new_a):
        column = []
        for i in range(16):
            hit = np.flatnonzero(transform[:, i])
            assert len(hit) == 1
            value = complex(transform[hit[0], i])
            assert value in (1, -1)
            column.append((int(hit[0]), (int(value.real), 0)))
        corrected.append(column)
    with gzip.open(lowering.PAYLOAD, "rt") as handle:
        payload = json.load(handle)["modules"]
    external = list(itertools.combinations(range(9), 2))
    ext_map = {ex: old.vector_transport(ex, "36") for ex in external}
    records = [row[0] for row in payload["36"]]
    original_source = old.source_column(records, external, ext_map, original)
    repaired_source = old.source_column(records, external, ext_map, corrected)
    assert len(original_source) == len(repaired_source) == 10304
    repaired_residual = [len(lie_action(repaired_source, s, k)) for s, k in checks]
    assert repaired_residual == [0, 0, 0, 0]
    old_residual = len(lie_action(original_source, *checks[0]))
    assert old_residual > 0
    s = h[0] @ h[8]
    k = np.array([[np.trace((s @ h[i] - h[i] @ s) @ h[j]) / 32
                   for i in range(9)] for j in range(9)])
    assert not lie_action(repaired_source, s, k)

    report = {
        "schema": "strict-fourform330-projected-d-spinor-variance-independent-audit-v1",
        "passed": True,
        "original_theta4_injectivity_inference_valid": False,
        "spin9_dual_metric_antidiagonal_signs": [sigma[i] for i in range(16)],
        "simple_root_single_particle_checks": 4 * 32,
        "exterior_degree_consequence": "The same 32 single-particle intertwining identities extend by the exterior derivation rule to every degree, including theta4 and theta6; source-image ranks require a fresh repaired computation.",
        "first_theta4_source_support": len(repaired_source),
        "original_first_source_simple_root0_residual_support": old_residual,
        "repaired_first_source_simple_root_residual_supports": repaired_residual,
        "repaired_first_source_cartesian_H0_H8_residual_support": 0,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (lowering.PAYLOAD, abstract.OUT, charge.GAMMA, charge.SCREEN)},
        "scope": "Exact source variance repair and first-column Lie canary only. No corrected theta4/theta6 rank, low-grade no-lift, C_sigma, or Fhat conclusion.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
