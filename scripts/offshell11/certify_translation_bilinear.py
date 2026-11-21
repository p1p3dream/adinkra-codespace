#!/usr/bin/env python3
"""Exact generic and null translation-bilinear ranks in the frozen basis."""
import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
layout = json.loads((ROOT / 'docs/11d-offshell-work/P00/legacy-layouts.json').read_text())['formats']['H1760MJ1']
path = ROOT / layout['path']
assert path.stat().st_size == layout['expected_bytes']
assert hashlib.sha256(path.read_bytes()).hexdigest() == layout['sha256']
with path.open('rb') as stream:
    stream.seek(8 + 2 * 1024 * 8)
    raw_gamma = stream.read(11 * 1024)
    raw_charge = stream.read(1024)
assert len(raw_gamma) == 11 * 1024 and len(raw_charge) == 1024


def matrix(raw):
    return [[int.from_bytes(raw[32 * row + col:32 * row + col + 1], 'little', signed=True)
             for col in range(32)] for row in range(32)]


gamma = [matrix(raw_gamma[1024 * a:1024 * (a + 1)]) for a in range(11)]
charge = matrix(raw_charge)
assert charge == [[-value for value in row] for row in gamma[0]]
actions = []
for g in gamma:
    columns = []
    for col in range(32):
        hits = [(row, g[row][col]) for row in range(32) if g[row][col]]
        assert len(hits) == 1 and abs(hits[0][1]) == 1
        columns.append(hits[0])
    actions.append(columns)

clifford_checks = 0
for a in range(11):
    for b in range(11):
        for spin in range(32):
            mid, sb = actions[b][spin]
            out1, sa = actions[a][mid]
            mid, sa2 = actions[a][spin]
            out2, sb2 = actions[b][mid]
            got = [0] * 32
            got[out1] += sa * sb
            got[out2] += sb2 * sa2
            want = 2 * (-1 if a == 0 else 1) if a == b else 0
            assert got == [want if row == spin else 0 for row in range(32)]
            clifford_checks += 1


def multiply(left, right):
    return [[sum(left[i][k] * right[k][j] for k in range(32))
             for j in range(32)] for i in range(32)]


def add(left, right, right_scale=1):
    return [[left[i][j] + right_scale * right[i][j] for j in range(32)]
            for i in range(32)]


def scalar_identity(scale):
    return [[scale if i == j else 0 for j in range(32)] for i in range(32)]


def rational_rank(rows):
    work = [[Fraction(value) for value in row] for row in rows]
    pivot_row = 0
    for col in range(32):
        pivot = next((row for row in range(pivot_row, 32) if work[row][col]), None)
        if pivot is None:
            continue
        work[pivot_row], work[pivot] = work[pivot], work[pivot_row]
        scale = work[pivot_row][col]
        work[pivot_row] = [value / scale for value in work[pivot_row]]
        for row in range(pivot_row + 1, 32):
            factor = work[row][col]
            if factor:
                work[row] = [work[row][j] - factor * work[pivot_row][j]
                             for j in range(32)]
        pivot_row += 1
    return pivot_row


assert multiply(charge, [[charge[j][i] for j in range(32)] for i in range(32)]) == scalar_identity(1)
for g in gamma:
    bilinear = multiply(charge, g)
    assert bilinear == [[bilinear[j][i] for j in range(32)] for i in range(32)]

timelike = gamma[0]
null = add(gamma[0], gamma[1])
null_partner = add(gamma[0], gamma[1], -1)
mutated = add(gamma[0], gamma[1], 2)
assert multiply(timelike, timelike) == scalar_identity(-1)
assert multiply(null, null) == scalar_identity(0)
assert add(multiply(null, null_partner), multiply(null_partner, null)) == scalar_identity(-4)
assert multiply(mutated, mutated) == scalar_identity(3)
assert rational_rank(timelike) == rational_rank(multiply(charge, timelike)) == 32
assert rational_rank(null) == rational_rank(multiply(charge, null)) == 16
assert rational_rank(mutated) == rational_rank(multiply(charge, mutated)) == 32

# The exact anticommutator gives ker(slash p) subset im(slash p) at null p:
# if A v=0 and A D + D A=-4 I, then v=-(1/4) A D v.
# Since A^2=0, im A subset ker A. Thus both spaces have dimension 16.
print(json.dumps({
    'schema': 'offshell11-translation-bilinear-rank-v1',
    'basis_sha256': layout['sha256'],
    'ring': 'Q',
    'bilinear': 'C (p0 Gamma^0 + ... + p10 Gamma^10), C=-Gamma^0',
    'clifford_vector_checks': clifford_checks,
    'symmetric_C_gamma_axes': 11,
    'charge_orthogonal': True,
    'non_null_example': {'p': [1] + [0] * 10, 'p_squared': -1, 'rank': 32},
    'null_example': {'p': [1, 1] + [0] * 9, 'p_squared': 0, 'rank': 16,
                     'nilpotence': 'A^2=0', 'partner': 'D=Gamma^0-Gamma^1',
                     'anticommutator': 'AD+DA=-4 I'},
    'wrong_null_control': {'p': [1, 2] + [0] * 9, 'p_squared': 3, 'rank': 32},
    'generic_rank_argument': 'slash(p)^2=p^2 I, C invertible; rank 32 on p^2 != 0',
    'null_rank_argument': 'A^2=0 and AD+DA=-4I imply im A=ker A, rank 16',
    'scope': 'frozen internal charge bilinear only; not an off-shell quotient or a physical action',
}, indent=2, sort_keys=True))
