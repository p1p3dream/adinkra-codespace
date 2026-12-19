#!/usr/bin/env python3
"""Independent all-row audit of the positive grade-24 A330 source map."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from generate_level18_direct_kernels import WEIGHTS
from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
TRUN = BASE / "curvature-fourform-grade24-transverse-stream-v1"
LRUN = BASE / "curvature-fourform-grade24-longitudinal-stream-v1"
TNAMES = ("q0-theta24", "q2-theta28-00010", "q2-theta28-10002")
LNAMES = ("q0-theta24", "q1-theta26", "q2-theta28-00010", "q3-theta30")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stream(run: Path, name: str) -> tuple[int, int, list[dict[int, int]]]:
    blob = (run / f"{name}.bin").read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", blob, 8)
    at = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, at)[0]
        at += 4
        values = {}
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", blob, at)
            at += 12
            assert 0 <= cell < cells and value and cell not in values
            values[cell] = value
        channels.append(values)
    assert at == len(blob)
    return cells, grade, channels


def determinant(matrix: list[list[int]]) -> int:
    work = [[Fraction(x) for x in row] for row in matrix]
    result = Fraction(1)
    for k in range(len(work)):
        pivot = next(i for i in range(k, len(work)) if work[i][k])
        if pivot != k:
            work[k], work[pivot] = work[pivot], work[k]
            result = -result
        value = work[k][k]
        result *= value
        for i in range(k + 1, len(work)):
            factor = work[i][k] / value
            for j in range(k, len(work)):
                work[i][j] -= factor * work[k][j]
    assert result.denominator == 1
    return int(result)


def fock_coverage(weight: tuple[int, ...], states: tuple[int, ...]) -> dict[int, int]:
    def vector(mask: int) -> tuple[int, ...]:
        return tuple(sum(WEIGHTS[i][axis] for i in range(16) if mask & (1 << i))
                     for axis in range(5))

    counts = Counter((mask.bit_count(), vector(mask)) for mask in states)
    return {shift: sum(n * counts.get((degree + shift,
                        tuple(a + b for a, b in zip(lam, weight))), 0)
                       for (degree, lam), n in counts.items())
            for shift in range(-16, 17, 2)}


def main() -> None:
    preflight = json.loads((BASE / "actual-image-curvature-fourform-grade24-preflight.json").read_text())
    assert [x["hom_dimension"] for x in preflight["hom_channels"]] == [1, 1, 3, 1, 0]
    fourform = Counter(add(*(VECTOR[i] for i in indices))
                       for indices in itertools.combinations(range(11), 4))
    assert decompose(fourform) == {"00010": 1}
    independent_hom = []
    for q in range(5):
        source_reps = decompose(tensor(sym_weights(q), fourform))
        target_reps = fixture(24 + 2 * q)
        independent_hom.append({label: source_reps[label] * target_reps[label]
                                for label in source_reps.keys() & target_reps.keys()})
    assert independent_hom == [
        {"00010": 1}, {"00100": 1},
        {"00010": 2, "10002": 1}, {"00100": 1}, {},
    ]
    transverse = [stream(TRUN, name) for name in TNAMES]
    longitudinal = [stream(LRUN, name) for name in LNAMES]
    assert [(cells, grade) for cells, grade, _ in transverse] == [
        (1312584, 8), (1312584, 4), (1312584, 4)]
    assert [(cells, grade) for cells, grade, _ in longitudinal] == [
        (1639960, 8), (1639960, 6), (1639960, 4), (1639960, 2)]

    tc = (-3, -2, 0)
    lc = (-3, -10, 24, 154)
    for columns, factors in ((transverse, tc), (longitudinal, lc)):
        for operator in (1, 2, 3):
            keys = set().union(*(column[2][operator] for column in columns))
            assert all(sum(factor * column[2][operator].get(cell, 0)
                           for factor, column in zip(factors, columns)) == 0
                       for cell in keys)
    tf = {cell: sum(factor * column[2][0].get(cell, 0)
                    for factor, column in zip(tc, transverse))
          for cell in set().union(*(column[2][0] for column in transverse))}
    lf = {cell: sum(factor * column[2][0].get(cell, 0)
                    for factor, column in zip(lc, longitudinal))
          for cell in set().union(*(column[2][0] for column in longitudinal))}
    tf = {cell: value for cell, value in tf.items() if value}
    lf = {cell: value for cell, value in lf.items() if value}
    assert len(tf) == 80 and tf[90876] == 6842880
    assert len(lf) == 548 and lf[77186] == 1140480

    ta = [transverse[0][2][3].get(10607, 0), 0,
          transverse[1][2][3].get(10607, 0), 0,
          transverse[2][2][3].get(10607, 0)]
    th = [0, 0, 0, 0, transverse[2][2][3].get(11969, 0)]

    def rows(branch: int) -> list[list[int]]:
        output = [ta, th]
        for operator, cell in ((branch, 740788), (3, 13884), (3, 16139)):
            values = [column[2][operator].get(cell, 0) for column in longitudinal]
            # The two q2 geometric channels coincide on longitudinal A.
            # Hook entries are removed using the separating transverse row.
            output.append([values[0], values[1], values[2], values[2], 0])
        return output

    plus, minus = rows(1), rows(2)
    assert determinant(plus) == -6912277236876727812096000000
    assert determinant(minus) == 6912277236876727812096000000
    # With one known six-column kernel and a nonzero five-column minor,
    # the complete constrained-source kernel has dimension exactly one.
    assert [-3, -10, -2, 26, 0, 154] == [lc[0], lc[1], tc[1], lc[2] - tc[1], 0, lc[3]]

    pbw_path = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"
    pbw = pbw_path.read_bytes()
    assert pbw[:8] == b"OMEGAPB1"
    states = struct.unpack_from("<65536I", pbw, 64)
    coverage_t = fock_coverage((2, 2, 2, 2, 0), states)
    coverage_l = fock_coverage((2, 2, 2, 0, 0), states)
    assert {k: v for k, v in coverage_t.items() if v} == {2: 1312584}
    assert {k: v for k, v in coverage_l.items() if v} == {2: 1639960}

    source_t = json.loads((BASE / "actual-image-curvature-fourform-grade24-transverse-sources.json").read_text())
    source_l = json.loads((BASE / "actual-image-curvature-fourform-grade24-longitudinal-sources.json").read_text())
    source_h = json.loads((BASE / "actual-image-curvature-fourform-grade24-10002-source.json").read_text())
    old_l = json.loads((BASE / "actual-image-curvature-fourform-longitudinal-sources.json").read_text())
    assert source_t["B4Z4"] == old_l["B4Z4"] == -16
    assert old_l["B3Z3"] == 16 and source_h["physical_source_weight"] == [-2, -2, -2, -2, 0]
    assert source_l["input"].startswith("p=z, p²=1")

    seal_path = BASE / "actual-image-curvature-fourform-grade24-full-hom-positive.json"
    seal = json.loads(seal_path.read_text())
    assert seal["passed"] and seal["unique_primitive_constrained_coefficients"] == [-3, -10, -2, 26, 0, 154]
    assert seal["C_plus_rank5_minor"] == determinant(plus)
    assert seal["C_minus_rank5_minor"] == determinant(minus)
    assert seal["four_mode_byte_identical_json_and_sparse"] and seal["sanitizer_errors"] == 0
    for relative, expected in seal["input_sha256"].items():
        assert sha(ROOT / relative) == expected

    paths = [pbw_path, seal_path,
             BASE / "actual-image-curvature-fourform-grade24-preflight.json",
             BASE / "actual-image-curvature-fourform-grade24-transverse-sources.json",
             BASE / "actual-image-curvature-fourform-grade24-longitudinal-sources.json",
             BASE / "actual-image-curvature-fourform-grade24-10002-source.json",
             BASE / "actual-image-curvature-fourform-longitudinal-sources.json"]
    paths += [TRUN / f"{name}.bin" for name in TNAMES]
    paths += [LRUN / f"{name}.bin" for name in LNAMES]
    receipt = {
        "schema": "p06-curvature-fourform-grade24-full-independent-audit-v1",
        "passed": True,
        "complete_Hom_dimensions_by_q": [1, 1, 3, 1, 0],
        "unique_primitive_coefficients": [-3, -10, -2, 26, 0, 154],
        "rank5_minors": [determinant(plus), determinant(minus)],
        "all_weight_shift_cells": {"transverse210": {"2": 1312584},
                                   "longitudinal120": {"2": 1639960}},
        "all_cell_M_N_zero_both_branches": True,
        "Fhat_nonzero": {"transverse210": [80, 90876, 6842880],
                         "longitudinal120": [548, 77186, 1140480]},
        "generic_nonnull_rank": 330,
        "generic_rank_reason": "At unit nonnull p, Lambda4(V11)=210+120 as inequivalent irreducible Spin10 modules. The map is equivariant, and both highest images are nonzero, hence injective on each and on their sum.",
        "global_source_identity_reason": "Gamma upper-form sources, invariant L, p²A, p wedge i_p A, and p² i_p A are Lorentz covariant. Their formal degrees k=(8,6,4,2) and momentum degrees q=(0,1,2,3) have common scaling q+k/2=4. The nonnull Lorentz orbit plus dilation is dense, so polynomial M/N identities extend to all momenta.",
        "scope": "A polynomial grade24 full A330 constrained source and generic-nonnull rank330 image. No intrinsic null84 retention, curvature-to-field gauge presentation, supersymmetry chain map, or off-shell action.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in paths},
    }
    output = BASE / "actual-image-curvature-fourform-grade24-full-independent-audit.json"
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(output))


if __name__ == "__main__":
    main()
