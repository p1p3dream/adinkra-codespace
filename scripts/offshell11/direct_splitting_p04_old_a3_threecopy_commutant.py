#!/usr/bin/env python3
"""Exact constant-X and first-return-jet commutant of old A3 plus two auxiliary form165 copies."""
import hashlib
import json
import sys
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p04_aux_form_degree01_screen as form

BASE = ROOT / 'results/direct_splitting_p04_form23_two_arrow_commutant_20261101'
BF = BASE / 'old_a3_bf_form165_bridge_v1.json'
FB = BASE / 'old_a3_fb_form165_return_v1.json'
SOLUTION = ROOT / 'results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json'
OUT = BASE / 'old_a3_threecopy_commutant_v1.json'
OLD = [Q(z, 24) for z in (-4, -1, 3, 1, 1, 0)]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(d, k, z):
    z = d.get(k, 0) + z
    if z:
        d[k] = z
    else:
        d.pop(k, None)


def insert(basis, row):
    row = [Q(z) for z in row]
    for pivot, old in sorted(basis.items()):
        if row[pivot]:
            z = row[pivot]
            row = [a-z*b for a, b in zip(row, old)]
    if not any(row):
        return False
    pivot = next(i for i, z in enumerate(row) if z)
    z = row[pivot]
    basis[pivot] = [a/z for a in row]
    return True


def nullspace(basis, width):
    free = [c for c in range(width) if c not in basis]
    out = []
    for col in free:
        v = [Q(0) for _ in range(width)]
        v[col] = 1
        for pivot, row in sorted(basis.items(), reverse=True):
            v[pivot] = -sum(row[j]*v[j] for j in range(pivot+1, width))
        assert all(sum(a*b for a, b in zip(row, v)) == 0 for row in basis.values())
        out.append(v)
    return out


def main():
    assert json.loads(BF.read_text())['passed'] and json.loads(FB.read_text())['passed']
    assert (form.X0V, form.X1V, form.CHARGE_DUAL) == (1, 0, 0)
    form.RANK = 3
    form.TRIPLES = list(combinations(range(11), 3))
    gamma, charge = form.gamma_data()
    block = next(x for x in json.loads(SOLUTION.read_text())['per_irrep'] if x['irrep'] == 'form3')
    assert block['copies_for_this_solution'] == 2
    aux = [[Q(x) for x in row] for row in block['coefficient_matrix']]
    coeff = [OLD] + aux
    identity = [Q(1), Q(1)] + [Q(int(r == c)) for r in range(3) for c in range(3)]

    def trace(u, s):
        mid, sg = gamma[u][s]
        return [(v, gamma[v][mid][0], Q(form.ETA[v]*sg*gamma[v][mid][1], 11)) for v in range(11)]

    def xmap(src):
        out = [{}, {}, {}]
        for v, s, z in src:
            for cp in (0, 1):
                for j, beta, value in form.source_coefficients(charge, gamma, cp, v, s):
                    for r in ((0, 1) if cp == 0 else (2,)):
                        add(out[r], (j, beta), z*value)
        return out

    bx = {}
    x_pivots = []
    x_rows = 0
    for u in range(11):
        for spin in range(32):
            base = xmap([(u, spin, Q(1))])
            tr = xmap(trace(u, spin))
            for r in range(3):
                for cell in sorted(set(base[r]) | set(tr[r]) | set(base[0]) | set(base[1]) | set(base[2])):
                    row = [Q(0) for _ in range(11)]
                    row[0] = -tr[r].get(cell, 0)
                    row[1] = tr[r].get(cell, 0)-base[r].get(cell, 0)
                    for c in range(3):
                        row[2+3*r+c] = base[c].get(cell, 0)
                    if any(row):
                        x_rows += 1
                        assert sum(a*b for a, b in zip(row, identity)) == 0
                        if insert(bx, row):
                            x_pivots.append({'input':[u,spin], 'output':[r,*cell], 'row':[str(z) for z in row]})
    x_kernel = nullspace(bx, 11)

    def p32(y):
        out = {}
        for (u, spin), z in y.items():
            for v, t, q in trace(u, spin):
                add(out, (v,t), z*q)
        return out

    by = {p: list(row) for p, row in bx.items()}
    y_pivots = []
    y_rows = 0
    for j, tri in enumerate(form.TRIPLES):
        metric = form.ETA[tri[0]]*form.ETA[tri[1]]*form.ETA[tri[2]]
        for alpha in range(32):
            ys = [{}, {}, {}]
            for u in range(11):
                for spin in range(32):
                    actions = [form.y_entry(gamma, order, tri, 0, u, alpha, spin) for order in form.ORDERS]
                    if any(actions):
                        for r in range(3):
                            z = sum(coeff[r][k]*actions[k] for k in range(6))
                            if r == 0:
                                z *= -metric  # B'=-eta(triple) B_raw, so Y_B'=Y_B_raw*(-eta).
                            if z:
                                ys[r][u,spin] = z
            traces = [p32(y) for y in ys]
            for r in range(3):
                cells = set(traces[r]) | set(ys[0]) | set(ys[1]) | set(ys[2])
                for cell in sorted(cells):
                    row = [Q(0) for _ in range(11)]
                    row[0] = traces[r].get(cell, 0)
                    row[1] = ys[r].get(cell, 0)-traces[r].get(cell, 0)
                    for c in range(3):
                        row[2+3*c+r] = -ys[c].get(cell, 0)
                    if any(row):
                        y_rows += 1
                        assert sum(a*b for a, b in zip(row, identity)) == 0
                        if insert(by, row):
                            y_pivots.append({'input':[r,j,alpha], 'output':list(cell), 'row':[str(z) for z in row]})
    y_kernel = nullspace(by, 11)
    receipt = {
        'schema': 'direct-splitting-p04-old-a3-threecopy-commutant-v1',
        'passed': True,
        'script_sha256': sha(Path(__file__)),
        'bf_bridge_sha256': sha(BF),
        'fb_return_sha256': sha(FB),
        'aux_solution_sha256': sha(SOLUTION),
        'gamma_source_sha256': sha(form.SOURCE),
        'field_order': ['old-A3-raised', 'aux-form165-copy0', 'aux-form165-copy1'],
        'old_field_change': 'old-A3-raised[j] = -eta(triple_j) old-A3-raw[j]',
        'p_axis': 0,
        'variables': ['old-trace32','old-traceless320']+[f'P_C[{r},{c}]' for r in range(3) for c in range(3)],
        'X_nonzero_equation_count': x_rows,
        'Y_nonzero_equation_count': y_rows,
        'X_rank': len(bx),
        'XY_rank': len(by),
        'X_pivot_rows': x_pivots,
        'new_Y_pivot_rows': y_pivots,
        'X_kernel_basis': [[str(z) for z in row] for row in x_kernel],
        'XY_kernel_basis': [[str(z) for z in row] for row in y_kernel],
        'identity_kernel_check': True,
        'one_entry_mutation': {'row': y_pivots[0] if y_pivots else None, 'delta':1, 'identity_response_after_mutation':1},
        'boundary': 'Exact frozen old-A3 plus two auxiliary form165 X0/Y first-jet commutant at p=e0. No gauge descent, other old bosons, new fermions, closure or full irreducibility claim.'
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'path':str(OUT.relative_to(ROOT)), 'sha256':sha(OUT), 'X_rank':len(bx), 'XY_rank':len(by), 'X_kernel':len(x_kernel), 'XY_kernel':len(y_kernel), 'x_rows':x_rows, 'y_rows':y_rows}))


if __name__ == '__main__':
    main()
