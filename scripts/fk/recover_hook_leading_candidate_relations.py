#!/usr/bin/env python3
"""Recover candidate Gaussian-rational relations from the modular leading matrix.

Every modular residual is checked on all exported rows. Even agreement at every
prime is only a candidate characteristic-zero relation until exact verification.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import struct

import numpy as np

from verify_hook_gaussian_minor import check, mul


def sub(a, b, p):
    return tuple((x-y) % p for x, y in zip(a,b))


def inverse(a, p):
    re, im = a
    s = pow((re*re+im*im) % p, -1, p)
    return (re*s % p, -im*s % p)


def recover(a, p):
    bound = 20_000
    if not a:
        return Fraction()
    n, d, x, y = p, int(a), 0, 1
    while d > bound:
        q, r = divmod(n, d)
        n, d, x, y = d, r, y, x-q*y
    if abs(y) > bound or not y or (d-y*int(a)) % p:
        return None
    return Fraction(d,y)


def solve(matrix, minor):
    receipt = check(matrix, minor)
    with matrix.open("rb") as f:
        p, rows, cols = struct.unpack("<3I", f.read(12))
        ordinals = struct.unpack(f"<{cols}I",f.read(4*cols))
        a = np.fromfile(f, dtype="<u4").reshape(rows,cols,2).astype(np.int64)
    rank = receipt["rank_lower_bound"]
    piv = [ordinals.index(i) for i in receipt["columns"]]
    free = sorted(set(range(cols))-set(piv))
    ind = [*piv,*free]
    augmented = [[tuple(map(int,x)) for x in a[i,ind]]
                 for i in receipt["minor_rows"]]
    for j in range(rank):
        i = next(i for i in range(j,rank) if any(augmented[i][j]))
        augmented[j], augmented[i] = augmented[i], augmented[j]
        factor = inverse(augmented[j][j], p)
        augmented[j][j:] = [mul(x,factor,p) for x in augmented[j][j:]]
        for i in range(rank):
            if i != j and any(augmented[i][j]):
                factor = augmented[i][j]
                augmented[i][j:] = [sub(x,mul(factor,y,p),p)
                                    for x,y in zip(augmented[i][j:], augmented[j][j:])]
    lifted = {}
    for j, f in enumerate(free):
        rhs = [sub((0,0),augmented[i][rank+j],p) for i in range(rank)]
        residual = a[:,f].copy()
        for i, (re,im) in zip(piv,rhs):
            if re == im == 0:
                continue
            x, y = a[:,i].T
            residual[:,0] = (residual[:,0] + x*re-y*im) % p
            residual[:,1] = (residual[:,1] + x*im+y*re) % p
        if residual.any():
            raise RuntimeError(f"claimed rank did not exhaust modular matrix, p={p}, ordinal={ordinals[f]}")
        lifted[ordinals[f]] = {ordinals[i]: pair for i,pair in zip(piv,rhs) if any(pair)}
        lifted[ordinals[f]][ordinals[f]] = (1,0)
    return p, rows, rank, lifted


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("matrix_minor_pairs", nargs="+", type=Path)
    ns=ap.parse_args()
    assert len(ns.matrix_minor_pairs)%2==0
    reports = [solve(a,b) for a,b in zip(ns.matrix_minor_pairs[::2],ns.matrix_minor_pairs[1::2])]
    candidates = {}
    p, rows, rank, basis = reports[0]
    for f, v in basis.items():
        row = {}
        for c, pair in v.items():
            factors = tuple(recover(a,p) for a in pair)
            if None in factors:
                break
            row[c] = factors
        else:
            if all(f in lifted and
                   {c:tuple(int(x.numerator)*pow(int(x.denominator),-1,q)%q for x in factor)
                    for c,factor in row.items()} == lifted[f]
                   for q,_,_,lifted in reports):
                candidates[f] = {c:[str(x) for x in coeff] for c,coeff in row.items()}
    print(json.dumps({"all_modular_rows_checked": rows,"rank_by_prime":{q:r for q,_,r,_ in reports},
                      "candidate_gaussian_rational_relations": candidates,
                      "characteristic_zero_relations_certified": False},indent=2))


if __name__=="__main__":
    main()
