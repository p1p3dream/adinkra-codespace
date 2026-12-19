#!/usr/bin/env python3
"""Exact small Spin9 highest-weight gate for the h=3 N2 correction space."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
V = (1, 2, 3, 4, 0, -4, -3, -2, -1)
PHYSICAL_GAMMA_INDEX = (2, 3, 4, 5, 0, 10, 9, 8, 7)
TARGET = (3, 3, 3, 1)


def sw(i):
    return tuple(1 - 2 * ((i >> (3 - a)) & 1) for a in range(4))


def vw(i):
    v = V[i]
    return tuple(2 if v == a + 1 else -2 if v == -(a + 1) else 0 for a in range(4))


SPIN_LOOKUP = {sw(i): i for i in range(16)}


def spin_raise(i, root):
    w = list(sw(i))
    w[root] += 2
    if root < 3:
        w[root + 1] -= 2
    return SPIN_LOOKUP.get(tuple(w))


def vector_raise(i, root):
    v = V[i]
    if root < 3:
        k = root + 1
        if v == k + 1:
            return V.index(k), 1
        if v == -k:
            return V.index(-(k + 1)), -1
    elif v == 0:
        return V.index(4), 2
    elif v == -4:
        return V.index(0), -1
    return None


def raise_state(state, root):
    out = defaultdict(int)
    for (v, a, b, c), coefficient in state.items():
        moved = vector_raise(v, root)
        if moved is not None:
            out[(moved[0], a, b, c)] += coefficient * moved[1]
        nxt = spin_raise(a, root)
        if nxt is not None:
            out[(v, nxt, b, c)] += coefficient
        nxt = spin_raise(b, root)
        if nxt is not None:
            if nxt != c:
                pair = tuple(sorted((nxt, c)))
                out[(v, a, *pair)] += coefficient * (1 if nxt < c else -1)
        nxt = spin_raise(c, root)
        if nxt is not None:
            if nxt != b:
                pair = tuple(sorted((b, nxt)))
                out[(v, a, *pair)] += coefficient * (1 if b < nxt else -1)
    return {key: value for key, value in out.items() if value}


def rref_nullspace(matrix, width):
    m = [[Fraction(x) for x in row] for row in matrix]
    pivots = []
    rank = 0
    for col in range(width):
        pivot = next((i for i in range(rank, len(m)) if m[i][col]), None)
        if pivot is None:
            continue
        m[rank], m[pivot] = m[pivot], m[rank]
        factor = m[rank][col]
        m[rank] = [x / factor for x in m[rank]]
        for i in range(len(m)):
            if i != rank and m[i][col]:
                factor = m[i][col]
                m[i] = [x - factor * y for x, y in zip(m[i], m[rank])]
        pivots.append(col)
        rank += 1
    basis = []
    for free in range(width):
        if free in pivots:
            continue
        vector = [Fraction(0)] * width
        vector[free] = 1
        for row, col in enumerate(pivots):
            vector[col] = -m[row][free]
        assert all(x.denominator == 1 for x in vector)
        basis.append(tuple(int(x) for x in vector))
    return rank, basis


def read_gamma():
    assert hashlib.sha256(GAMMA.read_bytes()).hexdigest() == GAMMA_SHA
    flat = struct.unpack_from("<11264h", GAMMA.read_bytes(), 72)
    return [[[flat[1024 * v + 32 * a + b] for b in range(32)]
             for a in range(32)] for v in range(11)]


def multiply(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(32)) for j in range(32)]
            for i in range(32)]


def phase_adapter(gamma):
    roots = [multiply(gamma[2 + i], gamma[8 + i]) for i in range(3)]
    roots.append(multiply(gamma[5], gamma[0]))
    # Every nonzero physical simple-root spinor arrow is -1. Solve the
    # diagonal basis phases so that all abstract arrows have coefficient +1.
    phase = {0: 1}
    changed = True
    while changed:
        changed = False
        for root, matrix in enumerate(roots):
            for a in range(16):
                b = spin_raise(a, root)
                if b is None:
                    continue
                coefficient = matrix[b][a]
                assert coefficient in (-1, 1)
                if a in phase and b not in phase:
                    phase[b] = phase[a] * coefficient
                    changed = True
                elif b in phase and a not in phase:
                    phase[a] = phase[b] * coefficient
                    changed = True
    assert len(phase) == 16
    for root, matrix in enumerate(roots):
        for a in range(16):
            b = spin_raise(a, root)
            for row in range(16):
                expected = phase[b] // phase[a] if row == b else 0
                assert matrix[row][a] == expected
    return tuple(phase[a] for a in range(16)), roots


def gamma_trace_highest(state, gamma, phase):
    """Physical gamma trace, transported into the abstract Chevalley basis."""
    result = defaultdict(int)
    for (v, a, b, c), coefficient in state.items():
        matrix = gamma[PHYSICAL_GAMMA_INDEX[v]]
        for row in range(16):
            if matrix[row][a]:
                result[(row, b, c)] += coefficient * phase[a] * matrix[row][a] * phase[row]
    return {key: value for key, value in result.items() if value}


def main():
    gamma = read_gamma()
    phases, roots = phase_adapter(gamma)
    gamma_covariance_checks = 0
    for root, operator in enumerate(roots):
        for vector, index in enumerate(PHYSICAL_GAMMA_INDEX):
            moved = vector_raise(vector, root)
            lhs = multiply(operator, gamma[index])
            rhs = multiply(gamma[index], operator)
            target = gamma[PHYSICAL_GAMMA_INDEX[moved[0]]] if moved else None
            for a in range(32):
                for b in range(32):
                    expected = moved[1] * target[a][b] if moved else 0
                    assert lhs[a][b] - rhs[a][b] == expected
                    gamma_covariance_checks += 1
    columns = [
        (v, a, b, c)
        for v in range(9)
        for a in range(16)
        for b in range(16)
        for c in range(b + 1, 16)
        if tuple(vw(v)[k] + sw(a)[k] + sw(b)[k] + sw(c)[k] for k in range(4)) == TARGET
    ]
    assert len(columns) == 14
    raised = [{key: 1} for key in columns]
    images = [[raise_state(x, root) for x in raised] for root in range(4)]
    root_rows = [len(set().union(*(set(x) for x in group))) for group in images]
    assert root_rows == [4, 4, 1, 4]
    rows = []
    for group in images:
        for key in sorted(set().union(*(set(x) for x in group))):
            rows.append([image.get(key, 0) for image in group])
    rank, basis = rref_nullspace(rows, len(columns))
    assert rank == 11 and len(basis) == 3
    states = [
        {column: coefficient for column, coefficient in zip(columns, vector) if coefficient}
        for vector in basis
    ]
    assert all(not raise_state(state, root) for state in states for root in range(4))
    traces = [gamma_trace_highest(state, gamma, phases) for state in states]
    trace_coeffs = [trace.get((0, 0, 1), 0) for trace in traces]
    assert trace_coeffs == [0, 3, 3], trace_coeffs
    assert all(set(trace) <= {(0, 0, 1)} for trace in traces)
    physical = [states[0], {
        key: states[2].get(key, 0) - states[1].get(key, 0)
        for key in set(states[1]) | set(states[2])
        if states[2].get(key, 0) - states[1].get(key, 0)
    }]
    assert all(not gamma_trace_highest(state, gamma, phases) for state in physical)
    assert all(not raise_state(state, root) for state in physical for root in range(4))
    receipt = {
        "schema": "p06-grade24-h3-type768-highest-v1",
        "target_doubled_weight": TARGET,
        "ambient_representation": "V9 tensor S16 tensor Lambda2(S16)",
        "target_weight_columns": columns,
        "raising_rows_by_simple_root": root_rows,
        "raising_rank": rank,
        "highest_nullity": len(basis),
        "highest_basis": [
            [[*key, value] for key, value in sorted(state.items())] for state in states
        ],
        "physical_gamma_sha256": GAMMA_SHA,
        "root_gamma_covariance_entry_checks": gamma_covariance_checks,
        "abstract_spinor_phase_from_physical": phases,
        "gamma_trace_values_on_highest_basis": trace_coeffs,
        "gamma_trace_normalization": (
            "Exact diagonal Chevalley spinor phases transport the archived "
            "physical gamma matrices. E_i=Gamma(v_(i+1))Gamma(w_(i+2)) "
            "for i=1,2,3 and E4=Gamma(v5)Gamma(z); all 16 basis phases "
            "are fixed by requiring each abstract simple-root arrow +1. "
            "The raw physical spinor basis is not the abstract basis."
        ),
        "physical128_tensor_lambda2_highest_basis": [
            [[*key, value] for key, value in sorted(state.items())] for state in physical
        ],
        "physical_type768_multiplicity": 2,
        "scope": "Abstract Spin9 source Clebsch only; no F(1), C_sigma, intrinsic lattice, or selector rank.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(OUT)
    print(hashlib.sha256(OUT.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
