#!/usr/bin/env python3
"""Exact fixed-nonnull hook gauge-extension rank screen."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from p04_aux429_projector import H
from p04_new_fermion1408_hook_fixed_rank import COORDS, projected_hook_basis

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/hook_gauge_extension_rank.json"
INDEX = {key: i for i, key in enumerate(COORDS)}


def insert(basis, column):
    v = {INDEX[k]: Fraction(z) for k, z in column.items() if z}
    for pivot in sorted(basis):
        c = v.get(pivot, 0)
        if c:
            for row, z in basis[pivot].items():
                w = v.get(row, 0) - c * z
                if w:
                    v[row] = w
                else:
                    v.pop(row, None)
    if not v:
        return False
    pivot = min(v)
    c = v[pivot]
    v = {row: z / c for row, z in v.items()}
    for old in basis.values():
        z = old.get(pivot, 0)
        if z:
            for row, value in v.items():
                w = old.get(row, 0) - z * value
                if w:
                    old[row] = w
                else:
                    old.pop(row, None)
    basis[pivot] = v
    return True


def add(a, b, sign=1):
    out = dict(a)
    for key, z in b.items():
        v = out.get(key, 0) + sign * z
        if v:
            out[key] = v
        else:
            out.pop(key, None)
    return out


def old_columns():
    for eps in range(32):
        for beta in range(32):
            yield {key: H(*key, 0, eps).get(beta, 0) for key in COORDS}


def new54_columns():
    for i in range(1, 11):
        for j in range(i + 1, 11):
            yield add(projected_hook_basis(i, 0, j), projected_hook_basis(j, 0, i))
    for i in range(1, 10):
        yield add(projected_hook_basis(i, 0, i), projected_hook_basis(10, 0, 10), -1)


def lorentz_symmetric65_columns():
    """At e0, P_hook(h_(i[a) p_(b]) for traceless h in Sym2 V."""
    # h_0j is a little-group vector10; h_00 is fixed by tracelessness and
    # its projected contribution vanishes, so h_ij span the other 55 slots.
    for j in range(1, 11):
        yield projected_hook_basis(0, 0, j)
    for i in range(1, 11):
        for j in range(i, 11):
            if i == j:
                yield projected_hook_basis(i, 0, i)
            else:
                yield add(projected_hook_basis(i, 0, j), projected_hook_basis(j, 0, i))


def new320_columns():
    for i in range(1, 11):
        for j in range(1, 11):
            for k in range(j + 1, 11):
                yield projected_hook_basis(i, j, k)


def main():
    old = {}
    for column in old_columns():
        insert(old, column)
    assert len(old) == 55
    basis54 = {k: dict(v) for k, v in old.items()}
    count54 = sum(insert(basis54, column) for column in new54_columns())
    basis320 = {k: dict(v) for k, v in old.items()}
    count320 = sum(insert(basis320, column) for column in new320_columns())
    both = {k: dict(v) for k, v in basis54.items()}
    count320_after54 = sum(insert(both, column) for column in new320_columns())
    sym65 = {}
    rank_sym65 = sum(insert(sym65, column) for column in lorentz_symmetric65_columns())
    old_sym65 = {k: dict(v) for k, v in old.items()}
    added_sym65 = sum(insert(old_sym65, column) for column in lorentz_symmetric65_columns())
    result = {
        "passed": (count54 == 54 and count320 == 320 and count320_after54 == 320
                   and len(both) == 429 and rank_sym65 == 64 and added_sym65 == 54),
        "momentum": "e0",
        "old_hook_gauge_rank": len(old),
        "added_stf54_rank_mod_old": count54,
        "added_spatial_hook320_rank_mod_old": count320,
        "added_hook320_rank_mod_old_plus_54": count320_after54,
        "complete_hook_rank": len(both),
        "lorentz_symmetric_traceless65_parameter": {
            "map": "G(p,h)=P_hook(h_{i[a} p_{b]}), h symmetric tracefree, with P_hook the metric Young/trace projector",
            "parameter_dimension": 65,
            "fixed_e0_image_rank": rank_sym65,
            "fixed_e0_rank_added_mod_old_gauge": added_sym65,
            "little_group_image": "10 + 54; vector10 is already in old K_A hook gauge",
            "polynomial_momentum_degree": 1,
            "equivariance_reason": "Built only from tensor product, contraction with p and metric Young/trace projection",
        },
        "scope": "Exact rational fixed-e0 projected hook429 images. The stated natural degree-one Lorentz-covariant symmetric65 map is an operator candidate, but these ranks do not construct a Q-stable gauge complex or acceptable physical quotient.",
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    assert result["passed"], result
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(result)


if __name__ == "__main__":
    main()
