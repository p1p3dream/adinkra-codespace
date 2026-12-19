#!/usr/bin/env python3
"""Recheck the canonical projected rank using a prime-field determinant, not the fitter."""

import argparse
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import struct


FIELDS = [1073741719, 1073741723, 1073741783]
COLS = 77
LITERAL_ROWS = 25344


def prime_determinant(a, p):
    n = len(a)
    assert all(len(row)==n for row in a)
    a = [row.copy() for row in a]
    det = 1
    for j in range(n):
        k = next((k for k in range(j,n) if a[k][j]), None)
        if k is None:
            return 0
        if k != j:
            a[k], a[j] = a[j], a[k]
            det = -det
        row = a[j]
        pivot = row[j]
        det = det * pivot % p
        inv = pow(pivot,p-2,p)
        for k in range(j+1,n):
            lower = a[k]
            z = lower[j]*inv % p
            if z:
                for c in range(j+1,n):
                    lower[c] = (lower[c]-z*row[c]) % p
    return det


def determinant_norm(raw, picks, p):
    # Over the prime field the block matrix of a+ib is [a -b; b a].
    # Its determinant is the field norm of the Gaussian determinant.
    real, imaginary = [], []
    for j in picks:
        row = struct.unpack_from(f"<{2*COLS}I",raw,8*COLS*j)
        real.append(list(row[::2]))
        imaginary.append(list(row[1::2]))
    mat = [x+[-v%p for v in y] for x,y in zip(real,imaginary,strict=True)]
    mat += [y+x for x,y in zip(real,imaginary,strict=True)]
    return prime_determinant(mat,p)


def verify(rank_path, matrices):
    meta = json.loads(rank_path.read_bytes())
    assert meta["schema"]=="11d-canonical-leading-fixed-77-rank-v1"
    assert meta["exact_momentum_pair_projection"]==[0,1,20]
    assert meta["covered_ordinals"]==list(range(COLS))
    assert meta["exact_zero_canonical_joint_kernel"] is True
    assert meta["full_cubic_computed"] is False and meta["physical_F_K_claim"] is False
    assert sorted(map(int,meta["rank_checks"]))==FIELDS
    assert sorted(meta["full_rank_witness_primes"])==FIELDS
    original_rows = [r for r in range(LITERAL_ROWS) if (r//64)%66 in (0,1,20)]
    assert len(original_rows)==1152
    row_index={r:j for j,r in enumerate(original_rows)}
    result={}
    for p in FIELDS:
        assert p%4==3 and all(p%j for j in range(3,isqrt(p)+1,2))
        m=meta["rank_checks"][str(p)]
        assert m["column_count"]==m["exact_finite_field_rank"]==COLS
        assert m["row_count"]==len(original_rows)
        assert m["pivot_ordinals"]==list(range(COLS)) and not m["right_kernel_columns"]
        ids=m["original_pivot_rows"]
        assert len(ids)==len(set(ids))==COLS
        raw=(matrices/f"p{p}.rows").read_bytes()
        assert len(raw)==8*COLS*len(original_rows)
        digest=sha256(raw).hexdigest()
        assert digest==m["selected_matrix_sha256"] and all(x<p for (x,) in struct.iter_unpack("<I",raw))
        picks=[row_index[j] for j in ids]
        det=determinant_norm(raw,picks,p)
        real,imag=m["independent_pivot_minor_value"]
        assert det and det==(real*real+imag*imag)%p
        assert determinant_norm(raw,[*picks[:-1],picks[0]],p)==0
        result[str(p)]=dict(
            selected_matrix_sha256=digest, minor_norm=det,
            rank=COLS, pivot_rows=ids, duplicate_pivot_row_negative_control=True)
    return dict(
        schema="11d-canonical-projected-77-independent-prime-field-check-v1",
        rank_receipt_sha256=sha256(rank_path.read_bytes()).hexdigest(),
        all_77_columns_independent=True, primes=result,
        selected_literal_rows=len(original_rows), momentum_pairs=[0,1,20],
        scope="Axis-retaining diagnostic, projected leading coefficients only",
        exact_zero_canonical_joint_kernel=True, physical_F_K_claim=False, full_cubic_computed=False)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("rank",type=Path)
    cli.add_argument("matrices",type=Path)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    args.output.write_text(json.dumps(verify(args.rank,args.matrices),indent=2,sort_keys=True)+"\n")
