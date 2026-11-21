#!/usr/bin/env python3
"""Exact four-channel grade26 A330 constrained-source no-go."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import Counter
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-longitudinal-stream-v1"
TRANSVERSE = BASE / "actual-image-curvature-fourform-grade26-transverse-join.json"
SOURCES = BASE / "actual-image-curvature-fourform-longitudinal-sources.json"
PBW = ROOT / "results/primitive_scalar_pbw_v2/device.json.bin"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse(name: str) -> tuple[int, int, list[dict[int, int]]]:
    b = (RUN / f"{name}.bin").read_bytes()
    assert b[:8] == b"P06GAV1\0"
    cells, grade = struct.unpack_from("<II", b, 8)
    offset = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", b, offset)[0]
        offset += 4
        values = {}
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", b, offset)
            offset += 12
            assert value and cell not in values
            values[cell] = value
        channels.append(values)
    assert offset == len(b)
    return cells, grade, channels


names = ("q0-theta26", "q1-theta28", "q2-theta30")
data = [sparse(name) for name in names]
assert [d[1] for d in data] == [6, 4, 2]
assert all(d[0] == 1639960 for d in data)
source_receipt = json.loads(SOURCES.read_text())
assert source_receipt['passed'] and source_receipt['B4Z4'] == -16 and source_receipt['B3Z3'] == 16
transverse = json.loads(TRANSVERSE.read_text())
assert transverse['passed'] and transverse['constrained_transverse_combination'] == 'q0 - 11 q2'


def rank_witness(branch: int) -> tuple[list[dict], list[list[int]]]:
    basis = []
    witnesses = []
    rows = []
    for channel in (branch, 3):
        keys = sorted(set().union(*(entry[2][channel] for entry in data)))
        for cell in keys:
            original = [entry[2][channel].get(cell, 0) for entry in data]
            row = [Fraction(x) for x in original]
            for pivot, normalized in basis:
                value = row[pivot]
                if value:
                    row = [x - value * y for x, y in zip(row, normalized)]
            pivot = next((j for j, value in enumerate(row) if value), None)
            if pivot is not None:
                value = row[pivot]
                basis.append((pivot, [x / value for x in row]))
                witnesses.append({"channel": "M_plus" if channel == 1 else "M_minus" if channel == 2 else "N_old",
                                  "cell": cell, "row": original})
                rows.append(original)
    assert len(basis) == 3
    return witnesses, rows


def determinant(a: list[list[int]]) -> int:
    assert len(a) == 3 and all(len(row) == 3 for row in a)
    return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))


plus, plus_rows = rank_witness(1)
minus, minus_rows = rank_witness(2)
assert [(x['channel'], x['cell']) for x in plus] == [('M_plus', 740788), ('N_old', 13884), ('N_old', 16139)]
assert [(x['channel'], x['cell']) for x in minus] == [('M_minus', 740788), ('N_old', 13884), ('N_old', 16139)]
assert plus_rows[0] == [-2882880, 443520, -31680]
assert plus_rows[1] == [-16640, 66560, -16640]
assert plus_rows[2] == [416000, 133120, 16640]
assert minus_rows[0] == [-x for x in plus_rows[0]] and minus_rows[1:] == plus_rows[1:]
assert determinant(plus_rows) == -11578858536960000
assert determinant(minus_rows) == 11578858536960000

pbw = PBW.read_bytes()
assert pbw[:8] == b"OMEGAPB1"
states = struct.unpack_from("<65536I", pbw, 64)


def weights(state: int) -> tuple[int, ...]:
    return tuple(sum(1 if ((a >> (4 - axis)) & 1) == 0 else -1
                     for a in range(16) if state & (1 << a)) for axis in range(5))


counts = Counter((state.bit_count(), weights(state)) for state in states)
target_weight = (2, 2, 2, 0, 0)
degree_cells = {}
for shift in range(-6, 7, 2):
    degree_cells[shift] = sum(n * counts.get((degree + shift, tuple(x + y for x, y in zip(weight, target_weight))), 0)
                              for (degree, weight), n in counts.items())
assert degree_cells == {-6: 0, -4: 0, -2: 0, 0: 0, 2: 1639960, 4: 0, 6: 0}

inputs = [PBW, TRANSVERSE, SOURCES, ROOT / "cuda/p06_curvature_fourform_longitudinal_membership_v1.cu",
          BASE / "actual-image-curvature-fourform-longitudinal-q0-mutant.bin", RUN / "q0-mutation.json"]
reports = {}
for name in names:
    original = (RUN / f"{name}.json").read_bytes()
    report = json.loads(original)
    assert report['passed'] and report['matrix_cells'] == report['matrix_checks'] == 1639960
    assert report['target_weight'] == list(target_weight)
    assert report['membership_nonzero'][0] == report['membership_nonzero'][1] == 4
    assert report['membership_nonzero'][2] == 60608
    for mode in ('replay', 'memcheck', 'synccheck'):
        path = RUN / f"{name}-{mode}.json"
        assert path.read_bytes() == original
        inputs.append(path)
        if mode != 'replay':
            log = RUN / f"{name}-{mode}.log"
            assert 'ERROR SUMMARY: 0 errors' in log.read_text()
            inputs.append(log)
    inputs += [RUN / f"{name}.json", RUN / f"{name}.bin",
               BASE / f"actual-image-curvature-fourform-longitudinal-{name}.bin"]
    reports[name] = report
mutation = json.loads((RUN / 'q0-mutation.json').read_text())
assert mutation['membership_first_value'] == [-2878920, 2878920, -18720]
assert mutation != reports['q0-theta26']

seal = {
    'schema': 'p06-curvature-fourform-grade26-full-hom-seal-v1',
    'passed': True,
    'hom_channels': ['q0 theta26 00010', 'q1 theta28 00100',
                     'q2 theta30 00010 p²A', 'q2 theta30 00010 p wedge i_p A'],
    'transverse210': 'The two q1/q2-second columns vanish; N_old(q0)=11 N_old(q2-p²) on every cell, so transverse source membership requires q2-p²=-11 q0.',
    'longitudinal120': 'On A=z wedge v1 wedge v2 wedge v3, both q2 maps equal Z4(A), so the three distinct source responses have rank3 in each C_sigma branch.',
    'full_weight_degree_shift_cells': {str(k): v for k, v in degree_cells.items()},
    'C_plus_rows': plus,
    'C_plus_determinant': determinant(plus_rows),
    'C_minus_rows': minus,
    'C_minus_determinant': determinant(minus_rows),
    'four_mode_byte_identical': True,
    'sanitizer_errors': 0,
    'mutation_first_M_plus_before_after': [-2882880, -2878920],
    'mutation_first_N_old_before_after': [-16640, -18720],
    'verdict': 'The complete homogeneous grade26 unrestricted A330 polynomial source Hom has zero intersection with C_plus and C_minus at p=z, hence no global map in this bounded family.',
    'scope': 'Only grade26 unrestricted four-form parameter source maps. The fixed-frame scalar unit from q0 and the transverse210 constrained candidate do not extend through longitudinal120. Other grades, on-shell-only domains, compensators, and full curvature-module comparison remain open.',
    'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in inputs},
}
target = BASE / 'actual-image-curvature-fourform-grade26-full-hom-no-go.json'
target.write_text(json.dumps(seal, indent=2, sort_keys=True) + '\n')
print(sha(target))
