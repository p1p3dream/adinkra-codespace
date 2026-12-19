#!/usr/bin/env python3
"""Independent Lorentz typing and rank replay for two 330 high16 channels."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import form165_strict_odd16_leading_probe as form165
import vector_grade14_odd16_n2_probe as n2
import vector_grade14_strict_source_high_row_exact as high
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
from vector_grade14_weyl_reduction import pairing

ROOT = Path(__file__).resolve().parents[2]
PRIMARY = ROOT / "results/direct_splitting_fourform330_high_20261031/receipt.json"
OUT = ROOT / "results/direct_splitting_fourform330_high_20261031/independent_audit.json"
TRIPLES = tuple(itertools.combinations(range(9), 3))
PAIRS = tuple(itertools.combinations(range(9), 2))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def zadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def zmul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def spin9_frame():
    blob = cd.GAMMA.read_bytes()
    assert blob[:8] == b"SQPGATE1"
    gamma = np.array(struct.unpack_from("<11264h", blob, 72),
                     dtype=np.int64).reshape(11, 32, 32)
    C = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        C[a, 31-a] = -1 if (a & 21).bit_count() & 1 else 1
    screen = json.loads(cd.SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * gamma[int(axis)] for axis, phase in row.items())
         for row in screen]
    return gamma, C, h


def spin16_matrices():
    monomial, _ = n2.read_gamma_maps()
    result = []
    for columns in monomial:
        matrix = np.zeros((16, 16), dtype=complex)
        for column, (row, value) in enumerate(columns):
            matrix[row, column] = complex(*value)
        result.append(matrix)
    return result


def moved(triple, r, s):
    """List of Spin9 vector-action outputs from one exterior triple."""
    for position, old in enumerate(triple):
        if old not in (r, s):
            continue
        new = s if old == r else r
        ordered = list(triple)
        ordered[position] = new
        if len(set(ordered)) != 3:
            continue
        inversions = sum(ordered[i] > ordered[j]
                         for i in range(3) for j in range(i + 1, 3))
        yield tuple(sorted(ordered)), (-2 if old == r else 2) * (-1 if inversions & 1 else 1)


def source_lie(g):
    coupling = {t: g[t[2]] @ g[t[1]] @ g[t[0]] for t in TRIPLES}
    checks = 0
    mutation = False
    for r, s in PAIRS:
        generator = g[r] @ g[s]
        vector_action = {t: np.zeros((16, 16), dtype=complex) for t in TRIPLES}
        for old in TRIPLES:
            for new, coefficient in moved(old, r, s):
                vector_action[new] += coefficient * coupling[old]
        for target in TRIPLES:
            lhs = generator @ coupling[target] + vector_action[target]
            rhs = coupling[target] @ generator
            assert np.array_equal(lhs, rhs), (r, s, target)
            checks += 16 * 16
        if (r, s) == (0, 1):
            mutation = any(not np.array_equal(generator @ coupling[t] + vector_action[t],
                                              coupling[t] @ (g[s] @ g[r]))
                           for t in TRIPLES)
    assert checks == 36 * 84 * 256 and mutation
    return coupling, checks, mutation


def operator_lie(gamma, C, h, dual):
    B = {t: C @ gamma[1] @ h[t[0]] @ h[t[1]] @ h[t[2]] for t in TRIPLES}
    words = {}
    for t, matrix in B.items():
        assert np.array_equal(matrix.T, -matrix)
        assert not np.any(matrix[:16, :]) and not np.any(matrix[16:, :16])
        transformed = {}
        for a in range(16, 32):
            for b in range(a + 1, 32):
                if not matrix[a, b]:
                    continue
                aa, sa = dual[a]
                bb, sb = dual[b]
                z = complex(matrix[a, b]) * (sa * sb)
                if aa > bb:
                    aa, bb, z = bb, aa, -z
                assert 16 <= aa < bb
                metric, degree = pairing(aa, bb)
                assert degree == 0
                transformed[aa-16, bb-16] = ((round(z.real), round(z.imag)), metric)
        assert len(transformed) == 8
        words[t] = transformed
    checks = 0
    for r, s in PAIRS:
        K = -(h[r] @ h[s]).T
        for t, matrix in B.items():
            rhs = np.zeros((32, 32), dtype=complex)
            for target, coefficient in moved(t, r, s):
                rhs += coefficient * B[target]
            assert np.array_equal(K @ matrix + matrix @ K.T, rhs), (r, s, t)
            checks += 1024
    assert checks == 36 * 84 * 1024
    opposite = 0
    for t in TRIPLES:
        correction = C @ gamma[6] @ h[t[0]] @ h[t[1]] @ h[t[2]]
        assert not np.any(correction[:16, 16:]) and not np.any(correction[16:, :])
        opposite += 1024
    assert opposite == 84 * 1024
    return words, checks, opposite


def rank_replay(coupling, operators, dual):
    l = cd.read_l(dual)
    _, inverse = cd.read_join()
    needed = {}
    for triple, matrix in coupling.items():
        entries = [(beta, complex(matrix[beta, 0])) for beta in range(16)
                   if matrix[beta, 0]]
        assert len(entries) == 1
        needed[triple] = entries[0]
    channels = {}
    for beta in sorted(beta for beta, _ in needed.values()):
        channels[beta] = [high.act_channel(source, 44, l, inverse)
                          for source in n2.source_channels(dual, beta)]
    assert sorted(channels) == list(range(15))
    totals = [defaultdict(lambda: (0, 0)), defaultdict(lambda: (0, 0))]
    for triple, (beta, sigma) in needed.items():
        multiplier = (round(sigma.real), round(sigma.imag))
        for index in range(2):
            image = form165.act(channels[beta][index], operators[triple])
            for key, value in image.items():
                totals[index][key] = zadd(totals[index][key], zmul(multiplier, value))
    raw = [{key: value for key, value in total.items() if value != (0, 0)}
           for total in totals]
    projected = [high.project6(output) for output in raw]
    assert [len(x) for x in raw] == [63, 63]
    assert [len(x) for x in projected] == [64, 64]
    anchors = ((1 << 8) | 110, (1 << 8) | 158)
    a, b = projected
    determinant = zadd(zmul(a.get(anchors[0], (0, 0)), b.get(anchors[1], (0, 0))),
                       tuple(-x for x in zmul(a.get(anchors[1], (0, 0)),
                                              b.get(anchors[0], (0, 0)))))
    assert determinant == (-1634991299832044904210401364273423974400000000, 0)
    return {"raw_support": [len(x) for x in raw],
            "projected_support": [len(x) for x in projected],
            "anchor_keys": [[1, 110], [1, 158]],
            "exact_gaussian_minor": list(determinant),
            "needed_source_spinor_columns": sorted(channels)}


def main():
    primary = json.loads(PRIMARY.read_text())
    assert primary["passed"]
    dual = cd.charge_dual()
    gamma, C, h = spin9_frame()
    source, source_checks, mutation = source_lie(spin16_matrices())
    words, operator_checks, opposite_checks = operator_lie(gamma, C, h, dual)
    rank = rank_replay(source, words, dual)
    assert source_checks == primary["source_lie_coordinate_checks"]
    assert operator_checks == primary["operator_lie_entry_checks"]
    assert opposite_checks == primary["opposite_null_block_checks"]
    assert rank["needed_source_spinor_columns"] == primary["needed_source_spinor_columns"]
    assert rank["raw_support"] == primary["raw_support"]
    assert rank["projected_support"] == primary["projected_support"]
    assert rank["exact_gaussian_minor"] == primary["exact_rank2_minor"][-2:]
    receipt = {
        "schema": "direct-splitting-fourform330-high-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "source_lie_matrix_entries_checked": source_checks,
        "source_lie_order_mutation_detected": mutation,
        "operator_lie_matrix_entries_checked": operator_checks,
        "opposite_null_block_entries_checked": opposite_checks,
        "rank_two_replay": rank,
        "source_component_type16_in_Csigma": bool(primary["source_component_type16_in_Csigma"]),
        "nakayama_scope": "The nonzero rank-two leading minor could give a unit high-head map only after the intrinsic Fhat image lattice and scalar-lattice comparison are identified. This receipt does not establish those transfers or a complete physical head.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, cd.GAMMA, cd.SCREEN, cd.SERIES, cd.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), rank["exact_gaussian_minor"])


if __name__ == "__main__":
    main()
