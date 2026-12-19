#!/usr/bin/env python3
"""Characteristic-zero upper bounds by integer lifts of complete left kernels."""
import argparse
import ctypes as ct
import hashlib
import json
from math import gcd, isqrt, lcm
from pathlib import Path

import numpy as np

from check_frozen_flat_a3_radical_rank import PIN, blocks


def lift(residue, p):
    bound = isqrt((p - 1) // 2)
    a, b, v, w = p, residue, 0, 1
    while b > bound:
        q, t = divmod(a, b)
        a, b, v, w = b, t, w, v - q*w
    if w < 0:
        b, w = -b, -w
    if w == 0 or w > bound or gcd(abs(b), w) != 1 or (b - w * residue) % p:
        raise ValueError('lift exceeds reconstruction bound')
    return b, w


def verify_lifts(m, wrapped, modular_rank, p):
    rows, cols = m.shape
    buf = np.zeros((rows-modular_rank, rows), dtype=np.uint64)
    got = wrapped(m.ctypes.data, rows, cols, p, buf.ctypes.data, len(buf))
    assert got == len(buf)
    if not got:
        return {'count': 0}
    # Every modular basis vector has its own free-coordinate unit row.
    one_hot = (np.count_nonzero(buf, axis=0) == 1)
    assert np.all(np.count_nonzero(buf[:, one_hot] == 1, axis=1) > 0)
    reconstruction = []
    den_max = num_max = 0
    for row in buf:
        parts = [lift(int(x), p) for x in row]
        common = lcm(*(d for _, d in parts))
        n = [a * (common // b) for a, b in parts]
        assert common % p
        assert all((int(x)*common-y) % p == 0 for x,y in zip(row,n))
        den_max = max(den_max, common)
        num_max = max(num_max, *(abs(a) for a in n))
        reconstruction.append(n)
    # Sparse literal products over integers, with a strict preflight bound.
    nnz = np.count_nonzero(m, axis=0).max()
    assert int(num_max)*int(nnz)*int(np.max(np.abs(m))) < 2**63
    rr, cc = np.nonzero(m.T)
    vec = np.array(reconstruction,dtype=np.int64).T
    values = m[cc,rr].astype(np.int64)
    start = np.r_[0, np.cumsum(np.bincount(rr,minlength=cols))[:-1]]
    counts = np.bincount(rr,minlength=cols)
    positive = start[counts!=0]
    assert np.count_nonzero(np.add.reduceat(values[:,None] * vec[cc],positive,axis=0)) == 0
    return {'count': got, 'maximum_lift_denominator': den_max,
            'maximum_lift_numerator': num_max,
            'verified_integer_products': got * cols,
            'integer_basis_sha256': hashlib.sha256(vec.astype('<i8').tobytes()).hexdigest()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('fixture','library','modular_receipt','output'):
        p.add_argument(name,type=Path)
    p.add_argument('degree',type=int,nargs='+')
    p.add_argument('--smaller-side',action='store_true')
    a = p.parse_args()
    raw = a.fixture.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PIN
    g = json.loads(raw)['gamma_columns']
    lookup = {x['radical_degree']:x for x in json.loads(a.modular_receipt.read_bytes())['degrees']}
    wrapped = ct.CDLL(str(a.library)).frozen_flat_a3_left_nullspace
    wrapped.argtypes = [ct.c_void_p,ct.c_long,ct.c_long,ct.c_ulong,ct.c_void_p,ct.c_long]
    wrapped.restype = ct.c_long
    complete = []
    for d in a.degree:
        lr = lookup[d]
        per = []
        side = 'right' if a.smaller_side and lr['columns'] < lr['rows'] else 'left'
        for (block,m), receipt in zip(blocks(g,d),lr['block_receipts']):
            assert block == receipt['xor']
            assert hashlib.sha256(m.tobytes()).hexdigest() == receipt['int8_matrix_sha256']
            rank = receipt['modular_ranks']['65537']
            if side == 'right':
                m = np.ascontiguousarray(m.T)
            for prime in (2147483647, 2305843009213693951):
                try:
                    report=verify_lifts(m,wrapped,rank,prime)
                except ValueError:
                    continue
                break
            else:
                raise ValueError((d,block,'no certified rational lift'))
            per.append({'xor':block, 'lift_prime':prime, **report})
            if a.smaller_side:
                print(f'{d} block {block} {side} lift {report["count"]}', flush=True)
        dimension = lr['columns'] - lr['rank_lower_bound']
        shift = lr['columns'] if side == 'right' else lr['rows']
        assert sum(r['count'] for r in per) == shift - lr['rank_lower_bound']
        complete.append({'radical_degree':d, 'rank':lr['rank_lower_bound'],
                         'kernel_dimension_per_active_coefficient':dimension,
                         f'lifted_independent_{side}_kernel_dimension':sum(r['count'] for r in per),
                         'certificates':per})
        a.output.write_text(json.dumps({'schema':('11d-null-flat-A3-radical-exact-integer-both-sides-v1' if a.smaller_side
                                                            else '11d-null-flat-A3-radical-exact-integer-upper-v1'),
                                       'fixture_sha256':PIN, 'degrees':complete},indent=2)+'\n')
        print(d,lr['rank_lower_bound'],dimension,flush=True)


if __name__ == '__main__':
    main()
