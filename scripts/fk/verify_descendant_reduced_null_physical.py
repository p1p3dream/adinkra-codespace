#!/usr/bin/env python3
"""Replay a stored reduced null descendant and its full physical state map."""

import argparse
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
import json
from pathlib import Path

from solve_descendant_prolongations import add, axpy
from solve_descendant_reduced_null_module import (
    FIBRES, I, derivative, dot, eliminate, field, mul, psi_embedding, terms,
)
from verify_descendant_prolongation_certificate import sha


ZERO = (0, 0)


def accum(row, label, value, scale=1):
    r, i = row.get(label, ZERO)
    a, b = value
    nxt = (r+scale*a, i+scale*b)
    if any(nxt):
        row[label] = nxt
    else:
        row.pop(label, None)


def gamma_word(gamma, axes, spin):
    sign = 1
    for axis in reversed(axes):
        spin, s = gamma[axis][spin]
        sign *= s
    return spin, sign


def action(d, m, values):
    if d >= 16:
        return {}
    n, phase = derivative(d, m)
    return {k: mul(phase, z) for k, z in values[n].items()}


def rank(vectors, n):
    rows = [{k: field(a)+I*field(b) for k, (a,b) in row.items()} for row in vectors]
    return n-len(eliminate(rows, n))


def euler(columns, values):
    for v in values:
        output = {}
        for k, z in v.items():
            for row, (a,b,c,d) in columns[k]:
                accum(output, row, mul(z, (Q(a,b), Q(c,d))))
        assert not output
    return len(values)


def build_metric_rows(cl, coord, pairs):
    gamma = cl["gamma_columns"]
    charge = {a: (d,s) for d, (a,s) in enumerate(cl["C_inverse_columns"])}
    rows = [[{} for _ in pairs] for _ in range(32)]
    for j, (a,b) in enumerate(pairs):
        for vector, axis in ((a,b), (b,a)):
            for z, (x, sign) in enumerate(gamma[axis]):
                d,c = charge[x]
                axpy(rows[d][j], coord[(vector-1)*32+z], Q(sign*c,2))
    return rows


def build_reverse(gamma, forms, pairs):
    # Read directly in the Cartesian radiation gauge. With (h_can,A_can)
    # equal to (2 h,-A), this is one half of the conventional reverse block.
    grav, flux = [[{} for _ in range(32)] for _ in range(2)]
    ipair = {p:k for k,p in enumerate(pairs)}
    for a,d in product(range(2,11),range(32)):
        for b,p in product(range(2,11),(0,1)):
            s,c = gamma_word(gamma, (p,b), d)
            add(grav[d], ((a-1)*32+s, ipair[tuple(sorted((a,b)))]), Q(-c,2))
        for i, mask in enumerate(forms):
            if mask & 3:
                continue
            axes = tuple(b for b in range(2,11) if mask >> b & 1)
            for p in (0,1):
                idx = (p,*axes)
                s,c = gamma_word(gamma, (a,*idx), d)
                add(flux[d], ((a-1)*32+s,i), Q(-c,12))
                if a in idx:
                    j = idx.index(a)
                    s,c = gamma_word(gamma, idx[:j]+idx[j+1:], d)
                    add(flux[d], ((a-1)*32+s,i), Q(3*c*(-1)**j,12))
    return grav,flux


def verify(data, cl, physical, seed, target):
    labels, forms, expr, zero_rows = terms(data, cl, physical)
    _, coord = psi_embedding(data, physical)
    assert seed["psi_coordinate_labels"] == [list(x) for x in labels]
    assert seed["form_masks"] == forms and len(seed["exact_solutions"]) == 1
    psi = [{} for _ in range(FIBRES)]
    for m,k,a,b,c,d in seed["exact_solutions"][0]["psi_seeds"]:
        assert 0 <= m < 256 and 0 <= k < 128 and k not in psi[m] and (a or c)
        psi[m][k] = (Q(a,b),Q(c,d))
    ambient = [{k:z for k,row in enumerate(coord) if any(z:=dot(row,v))} for v in psi]
    a3 = [{i:z for i,row in enumerate(expr[0]) if any(z:=dot(row,psi[m^1]))}
          for m in range(FIBRES)]
    pairs = list(combinations_with_replacement(range(2,11),2))
    h_rows = build_metric_rows(cl, coord, pairs)
    h = [{i:z for i,row in enumerate(h_rows[0]) if any(z:=dot(row,psi[m^1]))}
         for m in range(FIBRES)]

    # Check the 16 active Fock operations, including all 256 input monomials.
    clifford_checks = 0
    for a,b in combinations_with_replacement(range(16),2):
        for m in range(FIBRES):
            n,y = derivative(a,m)
            q,z = derivative(b,m)
            f,v = derivative(b,n)
            g,w = derivative(a,q)
            assert f == g
            s,t = mul(y,v)
            u,x = mul(z,w)
            assert (s+u,t+x) == ((2,0) if a == b else ZERO)
            assert a != b or f == m
            clifford_checks += 1

    grav, flux = build_reverse(cl["gamma_columns"], forms, pairs)
    for m,d in product(range(FIBRES),range(32)):
        actual_a, actual_h = action(d,m,a3), action(d,m,h)
        assert actual_a == {i:z for i,row in enumerate(expr[d]) if any(z:=dot(row,psi[m]))}
        assert actual_h == {i:z for i,row in enumerate(h_rows[d]) if any(z:=dot(row,psi[m]))}
        expected = {}
        for rows, vals in ((grav[d],h[m]),(flux[d],a3[m])):
            for (k,i),c in rows.items():
                if i in vals:
                    accum(expected,k,vals[i],c)
        assert action(d,m,ambient) == expected, (d,m)

    assert target["momentum_axes"] == [0,1]
    psi_euler, a3_euler = euler(target["psi"], ambient), euler(target["a3"], a3)
    diagonal = [i for i,(a,b) in enumerate(pairs) if a==b]
    assert all(all(sum(row.get(i,ZERO)[p] for i in diagonal)==0 for p in (0,1)) for row in h)
    # This radiation representative has p contraction and p^2 equal to zero,
    # so the trace check completes the Pauli-Fierz Euler verification.
    bosons = [{**hh, **{45+k:z for k,z in a.items()}} for hh,a in zip(h,a3)]
    assert not any((m.bit_count()%2==0 and v) or (m.bit_count()%2==1 and b)
                   for m,(v,b) in enumerate(zip(psi,bosons)))
    ranks = [rank(h,45),rank(a3,120),rank(ambient,320),rank(bosons,165)]
    assert ranks == [44,84,128,128]
    # Assembly is on the Euler gravitino subspace, independent of the
    # computed Fock section. The active equations detect all 128 directions.
    active_descendant_rows=[r for rows in expr[:16] for r in rows]
    active_rank=128-len(eliminate([{k:field(x) for k,x in r.items()}
                                   for r in active_descendant_rows],128))
    assert active_rank==128 and all(not any(rows) for rows in expr[16:])
    return {
        "physical_ranks_h_A_psi_and_joint_boson": ranks,
        "Clifford_anticommutator_cells": clifford_checks,
        "direct_A_descendant_cells": FIBRES*32*120,
        "direct_h_descendant_cells": FIBRES*32*45,
        "reverse_gravitino_cells": FIBRES*32*320,
        "Euler_columns_applied_to_exact_fibres": {"Rarita":psi_euler,"Maxwell":a3_euler},
        "metric_trace_and_transversality": True,
        "radical_equations_automatic_on_Euler_psi": True,
        "active_descendant_rank_on_Euler_psi": active_rank,
        "active_rows_for_radical_injectivity": len(active_descendant_rows),
        "radical_and_longitudinal_fixture_rows": zero_rows,
        "canonical_field_normalization": "h_can=2h; A_can=-A; reverse block is Q_can/2 in these coordinates",
        "scope": "Reference null momentum and reduced Clifford algebra; not a local off-shell source extraction.",
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("descendant", "clifford", "physical", "seed", "euler", "output"):
        ap.add_argument(name, type=Path)
    a = ap.parse_args()
    files = [a.descendant,a.clifford,a.physical,a.seed,a.euler]
    data,cl,physical,seed,target = (json.loads(p.read_bytes()) for p in files)
    assert seed["input_sha256"] == {p.name:sha(p) for p in files[:3]}
    out = verify(data,cl,physical,seed,target)
    out.update(schema="11d-reduced-null-physical-module-verification-v1",
               sha256={p.name:sha(p) for p in files})
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__ == "__main__":
    main()
