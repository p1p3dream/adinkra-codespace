#!/usr/bin/env python3
"""Solve the literal null descendant on a minimal active Clifford module."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
import json
from math import gcd, isqrt
from pathlib import Path

from solve_descendant_prolongations import add, axpy, shifts
from verify_descendant_prolongation_certificate import sha


PRIME, I = 65537, 256
FIBRES = 256
NPSI = 128


def field(x):
    x = Q(x)
    return x.numerator * pow(x.denominator, -1, PRIME) % PRIME


def eliminate(rows, n):
    pivots = {}
    for source in rows:
        row = {j: x % PRIME for j, x in source.items() if x % PRIME}
        while row:
            j = min(row)
            if j not in pivots:
                d = pow(row[j], -1, PRIME)
                pivots[j] = {k: v*d % PRIME for k, v in row.items()}
                break
            d = row[j]
            for k, v in pivots[j].items():
                x = (row.get(k, 0) - d*v) % PRIME
                if x:
                    row[k] = x
                else:
                    row.pop(k, None)
        if len(pivots) == n:
            return []
    columns = []
    for c in range(n):
        if c in pivots:
            continue
        vec = {c: 1}
        for j in sorted(pivots, reverse=True):
            x = -sum(v*vec.get(k, 0) for k, v in pivots[j].items()) % PRIME
            if x:
                vec[j] = x
        columns.append(vec)
    return columns


def signed_row(a, b, c):
    row = dict(a)
    axpy(row, b, -c)
    return row


def signed_scalar(m, j):
    return -1 if ((m & ((1 << j) - 1)).bit_count() & 1) else 1


def derivative(d, m):
    """Coefficient at output state m, with the translated input state."""
    j = d // 2
    s = signed_scalar(m, j)
    return (m ^ (1 << j),
            (0, s if m & (1 << j) else -s) if d % 2 else (s, 0))


def psi_embedding(data, physical):
    vshifts, _, _, bx = shifts(data)
    assert physical["second_sectors"] == list(range(32))
    # Build a 320-by-128 basis embedding of the independently verified Euler space.
    coord = [{} for _ in range(320)]
    labels = []
    for tau, block in enumerate(physical["second"]):
        labels_tau = sorted({j for expr in block["psi_kernel_coordinate_maps"] for j, _, _ in expr})
        lut = {j: len(labels)+i for i, j in enumerate(labels_tau)}
        labels.extend((tau, j) for j in labels_tau)
        for mu, expr in enumerate(block["psi_kernel_coordinate_maps"]):
            k = 32*mu+(tau ^ bx ^ vshifts[mu])
            coord[k] = {lut[j]: Q(n, d) for j, n, d in expr}
    assert len(labels) == NPSI
    return labels, coord


def terms(data, cl, physical):
    assert cl["reference_momentum"] == [int(a in data["momentum_axes"]) for a in range(11)]
    assert data["momentum_axes"] == [0, 1]
    # Independently recover the raw diagonal bracket from the covariant one.
    change = cl["C_inverse_columns"]
    b = data["translation_i_coefficient"]
    assert sorted(a for a, _ in change) == list(range(32))
    assert all(s in (-1, 1) for _, s in change)
    for d, (a, s) in enumerate(change):
        for e, (z, t) in enumerate(change):
            assert cl["D_bracket_imaginary_coefficients"][d][e] * s*t == b[a][z] == (
                2 if d == e and d < 16 else 0)
    labels, coord = psi_embedding(data, physical)
    expr = [[{} for _ in data["forms"]] for _ in range(32)]
    checks = 0
    for i, mask in enumerate(data["forms"]):
        for d, (a, s) in enumerate(change):
            for k, v in data["w2"][i][a]:
                axpy(expr[d][i], coord[k], Q(v, s))
            if d >= 16 or mask & 2:
                assert not expr[d][i], (d, i)
                checks += 1
    return labels, data["forms"], expr, checks


def local_and_join(expr, imaginary):
    mod = [[{k: field(x) for k, x in row.items()} for row in rd] for rd in expr[:16]]
    basis = []
    for m in range(FIBRES):
        # For each even/odd derivative pair the Fock bit flip is the same.
        # Eliminating A gives an independent, small system on this psi fibre.
        rows = (signed_row(ro, re, imaginary if m & (1 << j) else -imaginary)
                for j in range(8) for ro, re in zip(mod[2*j+1], mod[2*j]))
        basis.append(eliminate(rows, NPSI))
    offsets = [0]
    for s in basis:
        offsets.append(offsets[-1] + len(s))

    @lru_cache(maxsize=None)
    def row(m, d, i):
        source = mod[d][i]
        return {offsets[m]+v: sum(x*source.get(k, 0) for k, x in z.items()) % PRIME
                for v, z in enumerate(basis[m])}

    # D_0 has unit flip coefficient. D_0 A=M_0 psi determines all A.
    def global_rows():
        for m, j in product(range(FIBRES), range(1, 8)):
            n = m ^ 1 ^ (1 << j)
            s = signed_scalar(m, j)
            for i in range(len(expr[0])):
                yield signed_row(row(m, 2*j, i), row(n, 0, i), s)

    sol = eliminate(global_rows(), offsets[-1])
    unfolded = []
    for v in sol:
        out = {}
        for m, b in enumerate(basis):
            for j, vec in enumerate(b):
                for k, x in vec.items():
                    add(out, (m, k), x*v.get(offsets[m]+j, 0))
        unfolded.append({k: x % PRIME for k, x in out.items() if x % PRIME})
    return basis, unfolded


def recover(value):
    # The two specializations separate the rational real and imaginary parts.
    # The bounded reconstruction is only a guess until exact replay succeeds.
    bound = isqrt((PRIME - 1) // 2)
    for d in range(1, bound + 1):
        a = (value*d + PRIME//2) % PRIME - PRIME//2
        if abs(a) <= bound and gcd(a, d) == 1:
            return Q(a, d)
    raise ValueError(f"could not lift modular coefficient {value}")


def dot(row, v):
    return tuple(sum(x*v.get(k, (0, 0))[i] for k, x in row.items()) for i in (0, 1))


def mul(pair, ab):
    a, b = pair
    r, s = ab
    return (a*r-b*s, a*s+b*r)


def validate_solution(expr, mod_solution, conjugate):
    support = set(mod_solution) | set(conjugate)
    anchor = min(set(mod_solution) & set(conjugate))
    normal = pow(mod_solution[anchor], -1, PRIME)
    other = pow(conjugate[anchor], -1, PRIME)
    inv2, inv2i = pow(2, -1, PRIME), pow(2*I, -1, PRIME)
    psi, a3 = [{} for _ in range(FIBRES)], [{} for _ in range(FIBRES)]
    for m, k in support:
        plus, minus = mod_solution.get((m, k), 0)*normal, conjugate.get((m, k), 0)*other
        psi[m][k] = (recover((plus+minus)*inv2 % PRIME), recover((plus-minus)*inv2i % PRIME))
    for m in range(FIBRES):
        a3[m] = {i: z for i, row in enumerate(expr[0]) if any(z := dot(row, psi[m ^ 1]))}
    checks = 0
    for m, d in product(range(FIBRES), range(32)):
        for i, row in enumerate(expr[d]):
            value = dot(row, psi[m])
            if d < 16:
                k, phase = derivative(d, m)
                assert value == mul(phase, a3[k].get(i, (0, 0))), (m, d, i)
            else:
                assert value == (0, 0)
            checks += 1
    psi_span = [{k: field(a)+I*field(b) for k, (a,b) in vec.items()} for vec in psi]
    a_span = [{k: field(a)+I*field(b) for k, (a,b) in vec.items()} for vec in a3]
    return {
        "literal_equations_verified_over_Qi": checks,
        "psi_value_rank": NPSI - len(eliminate(psi_span, NPSI)),
        "A3_value_rank": len(expr[0]) - len(eliminate(a_span, len(expr[0]))),
        "psi_Fock_parities": sorted({m.bit_count() % 2 for m, x in enumerate(psi) if x}),
        "A3_Fock_parities": sorted({m.bit_count() % 2 for m, x in enumerate(a3) if x}),
        "psi_seeds": [[m, k, a.numerator, a.denominator, b.numerator, b.denominator]
                      for m, p in enumerate(psi) for k, (a,b) in sorted(p.items())],
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("descendant", "clifford", "physical", "output"):
        ap.add_argument(name, type=Path)
    args = ap.parse_args()
    files = [args.descendant, args.clifford, args.physical]
    data, cl, physical = (json.loads(p.read_bytes()) for p in files)
    assert physical["fixture_sha256"] == sha(args.descendant)
    labels, forms, expr, checks = terms(data, cl, physical)
    local, mod = local_and_join(expr, I)
    local_dims = Counter(map(len, local))
    print(json.dumps({"local_dimensions": local_dims, "global_modular_kernel": len(mod)}), flush=True)
    _, conjugates = local_and_join(expr, -I)
    assert len(mod) == len(conjugates) == 1
    result = {
        "schema": "11d-reduced-null-descendant-minimal-module-v1",
        "input_sha256": {p.name: sha(p) for p in files},
        "normalization": "D_raw=sqrt(i)*d, psi=sqrt(i)*v, d_even=c+a, d_odd=i*(c-a)",
        "null_momentum": [0,1],
        "gaussian_specializations": {"prime": PRIME, "i": [I, (-I) % PRIME]},
        "radical_and_longitudinal_rows_zero_on_Euler_psi": checks,
        "local_fibre_dimensions_mod_prime": local_dims,
        "global_kernel_dimension_upper_bound": len(mod),
        "psi_coordinate_labels": labels,
        "form_masks": forms,
        "exact_solutions": [validate_solution(expr, x, y) for x, y in zip(mod, conjugates)],
    }
    args.output.write_text(json.dumps(result, indent=2)+"\n")
    print(json.dumps([{k:v for k,v in x.items() if k != "psi_seeds"} for x in result["exact_solutions"]]))


if __name__ == "__main__":
    main()
