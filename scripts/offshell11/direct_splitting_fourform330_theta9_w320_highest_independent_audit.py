#!/usr/bin/env python3
"""Exact Gaussian-rational replay of theta-nine W320 highest projection."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_highest_gate as spin
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
AMBIENT = BASE / "theta9_w320_ambient_highest.json"
PRIMARY = BASE / "theta9_w320_physical_highest.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "theta9_w320_physical_highest_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(x, y):
    return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def div(x, y):
    q = y[0]*y[0]+y[1]*y[1]
    return ((x[0]*y[0]+x[1]*y[1])/q, (x[1]*y[0]-x[0]*y[1])/q)


def gaussian(value):
    a, b = int(round(value.real)), int(round(value.imag))
    assert value == complex(a, b)
    return a, b


def exact_rank(columns):
    pivots = {}
    for column in columns:
        row = {key: (Fraction(value[0]), Fraction(value[1]))
               for key, value in column.items() if value != (0, 0)}
        while row:
            lead = min(row)
            old = pivots.get(lead)
            if old is None:
                divisor = row[lead]
                pivots[lead] = {key: div(value, divisor) for key, value in row.items()}
                break
            factor = row[lead]
            row = {key: (row.get(key, (0, 0))[0]-mul(factor, old.get(key, (0, 0)))[0],
                         row.get(key, (0, 0))[1]-mul(factor, old.get(key, (0, 0)))[1])
                   for key in set(row)|set(old)}
            row = {key: value for key, value in row.items() if value != (0, 0)}
    return len(pivots)


def main():
    ambient = json.loads(AMBIENT.read_text())
    primary = json.loads(PRIMARY.read_text())
    assert ambient["passed"] and primary["passed"]
    g, c, h = scalar.frame()
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    spinor = bridge.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c@matrix@(-c) for matrix in gamma]
    vector = np.eye(11, dtype=complex)
    for i in range(9):
        vector[2:, 2+i] = 0
        for axis, value in adapter.vector_numerators(i):
            vector[2+axis, 2+i] = value
    inverse = np.linalg.inv(vector)
    roots = []
    for root in range(4):
        raising = np.zeros((11, 11), dtype=complex)
        for i in range(9):
            moved = spin.vector_raise(i, root)
            if moved is not None:
                raising[2+moved[0], 2+i] = moved[1]
        physical = vector@raising@inverse
        sigma = sum((physical[2+i, 2+j]/2*h[i]@h[j]
                     for i in range(9) for j in range(i+1, 9)),
                    np.zeros((32, 32), dtype=complex))
        roots.append((physical, -sigma.T))
    report_blocks = {}
    for label, block in ambient["blocks"].items():
        columns = []
        traces = []
        for seed in block["basis"]:
            raw = np.zeros((11, 32), dtype=complex)
            for ext, half, index, coefficient in seed:
                beta, unit = spinor[half][index]
                ket = complex(*unit)*c[:, beta]
                raw += coefficient*vector[:, ext, None]*ket[None, :]
            trace = sum((metric[a]*dual_gamma[a]@raw[a] for a in range(11)),
                        np.zeros(32, dtype=complex))
            projected = 11*raw-np.array([dual_gamma[a]@trace for a in range(11)])
            assert not np.any(sum((metric[a]*dual_gamma[a]@projected[a] for a in range(11)),
                                  np.zeros(32, dtype=complex)))
            for vec, dual_spinor in roots:
                assert not np.any(vec@projected+projected@dual_spinor.T)
            column = {(a, alpha): gaussian(projected[a, alpha])
                      for a in range(11) for alpha in range(32) if projected[a, alpha]}
            columns.append(column)
            traces.append(int(np.count_nonzero(trace)))
        rank = exact_rank(columns)
        assert rank == (4 if label == "16" else 2)
        expected = primary["blocks"][label]
        assert traces == expected["trace_nonzero_entries_by_ambient_seed"]
        assert rank == expected["projected_highest_ranks"]["65521"]
        assert [[[a, alpha, *value] for (a, alpha), value in sorted(column.items())]
                for column in columns] == expected["projected_basis_sparse"]
        report_blocks[label] = {"ambient_columns": len(columns), "exact_gaussian_rank": rank,
                                "trace_supports": traces, "all_four_roots_zero": True,
                                "projected_supports": [len(column) for column in columns]}
    # V11|Spin9 = 2*1 + 9 and S32|Spin9 = 2*16. Since 9*16 = 16+128,
    # ambient V11*S32 = 6*16+2*128. Clifford trace is onto 2*16, so
    # W320 = 4*16+2*128 and the observed highest ranks are complete.
    assert 6*16+2*128 == 11*32
    assert 4*16+2*128 == 320
    assert report_blocks["16"]["exact_gaussian_rank"] == 4
    assert report_blocks["128"]["exact_gaussian_rank"] == 2
    report = {
        "schema": "direct-splitting-fourform330-theta9-w320-highest-independent-audit-v1",
        "passed": True,
        "blocks": report_blocks,
        "complete_branching_argument": "(2*1+9)*(2*16)=6*16+2*128; surjective Clifford trace removes 2*16, leaving W320=4*16+2*128",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (AMBIENT, PRIMARY, PHASE, cd.GAMMA, cd.SCREEN)},
        "scope": "Independent physical W320 projector, corrected charge-dual bridge, exact Gaussian-rational 4x16 and 2x128 highest ranks, four-root and gamma-trace checks. Pairing with all theta-nine source highest copies and full target basis remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
