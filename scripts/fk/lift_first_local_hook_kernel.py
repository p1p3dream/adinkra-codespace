#!/usr/bin/env python3
"""Lift the kernel of the checked literal hook sample and verify it over Q."""
import argparse
from fractions import Fraction
import hashlib
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from verify_first_local_hook_rank import operands, verify


def reconstruct(a, p):
    if not a:
        return Fraction()
    limit = 20_000
    r0, r1, u0, u1 = p, int(a), 0, 1
    while r1 > limit:
        q, r = divmod(r0, r1)
        r0, r1, u0, u1 = r1, r, u1, u0 - q*u1
    assert 0 < abs(u1) <= limit and (u1 * int(a) - r1) % p == 0
    return Fraction(r1, u1)


def rectangular_lift(a, rank, p):
    """The first rank columns are an invertible square block."""
    for j in range(rank):
        found = np.flatnonzero(a[j:, j])
        assert len(found)
        i = int(found[0]) + j
        if i != j:
            a[[i, j]] = a[[j, i]]
        a[j, j:] = a[j, j:] * pow(int(a[j, j]), -1, p) % p
        coefficient = a[:, j].copy()
        coefficient[j] = 0
        a[:, j:] = (a[:, j:] - coefficient[:, None] * a[j, j:]) % p
    assert np.array_equal(a[:, :rank], np.eye(rank, dtype=np.int64))
    return (-a[:, rank:]) % p


def grad_rank(exact, nsource, p):
    projection = [[int(v.numerator) * pow(int(v.denominator), -1, p) % p
                   for v in col[nsource:]] for col in exact]
    i = 0
    for g in range(len(projection[0])):
        j = next((j for j in range(i, len(projection)) if projection[j][g]), None)
        if j is None:
            continue
        projection[i], projection[j] = projection[j], projection[i]
        inv = pow(projection[i][g], -1, p)
        z = [v * inv % p for v in projection[i]]
        for row in projection[i+1:]:
            q = row[g]
            row[:] = [(v - q*w) % p for v, w in zip(row, z)]
        i += 1
        if i == len(projection):
            break
    return i


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operands", type=Path)
    parser.add_argument("labels", type=Path)
    parser.add_argument("exact_riemann_kernel", type=Path)
    parser.add_argument("minor", type=Path)
    args = parser.parse_args()
    data = operands(args.operands, args.labels, args.exact_riemann_kernel)
    receipt = verify(data, args.minor)
    _, sources, lanes, offsets, edges, entries, _ = data
    b = args.minor.read_bytes()
    p, rows, _, rank = struct.unpack_from("<4I", b, 8)
    ri = np.frombuffer(b, dtype="<u4", count=rank, offset=24)
    ci = np.array(receipt["selected_basis_ordinals"], dtype=np.int64)
    free = sorted(set(range(lanes)) - set(ci))
    assert free
    k = np.zeros((sources, lanes), dtype=np.int64)
    inv = {int(d): pow(int(d), -1, p) for d in np.unique(entries[:, 3])}
    k[entries[:, 0], entries[:, 1]] = np.fromiter(
        (int(n) * inv[int(d)] % p for n, d in entries[:, 2:]),
        count=len(entries), dtype=np.int64)
    matrix = []
    for i in ri:
        loc = edges[offsets[i]:offsets[i+1]]
        matrix.append((loc[:, 1, None] * k[loc[:, 0]]).sum(axis=0) % p)
    matrix = np.array(matrix)[:, [*ci, *free]]
    nonunit = rectangular_lift(matrix, rank, p)
    kernel = json.loads(args.exact_riemann_kernel.read_bytes())
    ncols = kernel["columns"]
    basis = kernel["free_unit_kernel_basis_num_den"]
    coefficients, exact = [], []
    for j, fr in enumerate(free):
        z = [Fraction()] * lanes
        z[fr] = Fraction(1)
        for c, a in zip(ci, nonunit[:, j]):
            z[c] = reconstruct(a, p)
        coefficients.append(z)
        result = [Fraction()] * ncols
        for w, vector in zip(z, basis):
            if w:
                for c, n, d in vector:
                    result[c] += w * Fraction(int(n), int(d))
        exact.append(result)
    # Exact test uses integer vectors obtained by clearing each denominator.
    # Overflow is excluded by a bound on the full L1 norm of each CSR row.
    lift_int = []
    for v in exact:
        d = lcm(*(q.denominator for q in v[:sources]))
        lift_int.append([q.numerator * (d//q.denominator) for q in v[:sources]])
    norm = max(sum(abs(int(v)) for v in edges[offsets[i]:offsets[i+1], 1])
               for i in range(rows))
    zmax = max(abs(x) for v in lift_int for x in v)
    assert norm * zmax < 2**63
    d = np.array(lift_int, dtype=np.int64).T
    for i in range(rows):
        a = edges[offsets[i]:offsets[i+1]]
        assert not ((a[:, 1, None] * d[a[:, 0]]).sum(axis=0)).any(), (
            "rational lift fails the checked sample", i)

    def sparse(v):
        return [(i, str(x.numerator), str(x.denominator)) for i, x in enumerate(v) if x]

    result = {
        "schema": "11d-first-local-literal-hook-sample-rational-kernel-v1",
        "scope": "Exact sampled rows only. Full hook descent requires a separate global proof.",
        "verified_sample_rows": rows,
        "exact_sample_rank": rank,
        "sample_kernel_dimension": len(free),
        "free_ordinals_in_riemann_basis": free,
        "gradient_rank_lower_bound": grad_rank(exact, kernel["column_layout"]["metric_gradient"][0], p),
        "riemann_basis_sha256": hashlib.sha256(args.exact_riemann_kernel.read_bytes()).hexdigest(),
        "sample_operands_sha256": receipt["operand_sha256"],
        "minor_sha256": receipt["witness_sha256"],
        "column_layout": kernel["column_layout"],
        "kernel_coefficients_in_riemann_basis": [sparse(v) for v in coefficients],
        "kernel_vectors_in_declared_registers": [sparse(v) for v in exact],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
