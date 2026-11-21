#!/usr/bin/env python3
"""Independently reconstruct the device minor of the first local hook residual."""
import argparse
import hashlib
import json
import struct
from pathlib import Path

import numpy as np

PRIMES = (1073741783, 1073741723, 1073741719)


def operands(path, labels_path, kernel_path):
    blob = path.read_bytes()
    assert blob[:8] == b"FKGRD201"
    source, lanes, rows, nedges, nterms = struct.unpack_from("<5I", blob, 8)
    assert source == 10240 and 1 <= lanes <= 1024 and rows == 10240
    labels = json.loads(labels_path.read_bytes())
    kernel_bytes = kernel_path.read_bytes()
    kernel = json.loads(kernel_bytes)
    assert labels["riemann_basis_dimension"] == kernel["kernel_dimension"] == lanes
    assert labels["input_sha256"] == hashlib.sha256(kernel_bytes).hexdigest()
    assert labels["csr_nonzeros"] == nedges and labels["basis_nonzeros"] == nterms
    ids = labels["rows_degree_flat_row_pbw_ord_projector_denominator"]
    assert len(ids) == rows and len(set(tuple(x[:3]) for x in ids)) == rows
    assert all(0 <= r < {2: 605, 5: 5082}[d] and 0 <= m < 507 and s > 0
               for d, r, m, s in ids)
    i = 28
    offsets = np.frombuffer(blob, dtype="<u4", count=rows + 1, offset=i)
    assert offsets[0] == 0 and offsets[-1] == nedges
    assert (offsets[1:] >= offsets[:-1]).all()
    i += 4 * (rows + 1)
    edges = np.frombuffer(blob, dtype="<i4", count=2 * nedges, offset=i).reshape(nedges, 2)
    assert (edges[:, 0] >= 0).all() and (edges[:, 0] < source).all()
    assert (edges[:, 1] != 0).all()
    i += 8 * nedges
    assert i + 16 * nterms == len(blob)
    terms = np.frombuffer(blob, dtype="<i4", count=4 * nterms, offset=i).reshape(nterms, 4)
    literal = np.array([(c, lane, int(a), int(b))
                        for lane, vector in enumerate(kernel["free_unit_kernel_basis_num_den"])
                        for c, a, b in vector if c < source], dtype=np.int32)
    assert np.array_equal(terms, literal), "device basis differs from Riemann certificate"
    return blob, source, lanes, offsets, edges, terms, ids


def determinant(a, p):
    a = a.copy()
    out = 1
    for j in range(a.shape[0]):
        choices = np.flatnonzero(a[j:, j])
        if not len(choices):
            return 0
        i = j + int(choices[0])
        if i != j:
            a[[i, j]] = a[[j, i]]
            out = -out
        v = int(a[j, j])
        out = out * v % p
        if j + 1 < len(a):
            pivot = a[j, j+1:] * pow(v, -1, p) % p
            a[j+1:, j+1:] = (a[j+1:, j+1:] - a[j+1:, j, None] * pivot) % p
    return out


def verify(data, minor_path):
    blob, sources, lanes, offsets, edges, terms, labels = data
    witness = minor_path.read_bytes()
    assert witness[:8] == b"FKGRDM01"
    p, rows, cols, rank = struct.unpack_from("<4I", witness, 8)
    assert p in PRIMES and 0 < rows < len(offsets) and cols == lanes and 0 <= rank <= lanes
    assert len(witness) == 24 + 8 * rank + 4 * rank * rank
    ri = np.frombuffer(witness, dtype="<u4", count=rank, offset=24)
    ci = np.frombuffer(witness, dtype="<u4", count=rank, offset=24 + 4 * rank)
    assert len(set(ri.tolist())) == rank and all(i < rows for i in ri)
    assert list(ci) == sorted(set(ci)) and all(j < cols for j in ci)
    matrix = np.frombuffer(witness, dtype="<u4", offset=24 + 8 * rank).reshape(rank, rank)
    assert (matrix < p).all()
    k = np.zeros((sources, lanes), dtype=np.int64)
    inverses = {int(d): pow(int(d), -1, p) for d in np.unique(terms[:, 3])}
    k[terms[:, 0], terms[:, 1]] = np.fromiter(
        (int(n) * inverses[int(d)] % p for n, d in terms[:, 2:]),
        count=len(terms), dtype=np.int64)
    k = k[:, ci]
    independently = []
    for i in ri:
        local = edges[offsets[i]:offsets[i+1]]
        assert sum(abs(int(x)) for x in local[:, 1]) * (p - 1) < 2**63
        independently.append((local[:, 1, None] * k[local[:, 0]]).sum(axis=0) % p)
    assert np.array_equal(matrix, np.array(independently).reshape(rank, rank)), (
        "witness entries disagree with independent contraction")
    det = determinant(matrix.astype(np.int64), p)
    assert det
    return {
        "prime": p,
        "evaluated_rows": rows,
        "columns": cols,
        "rank_lower_bound": rank,
        "determinant_mod_prime": det,
        "selected_row_labels": [labels[i] for i in ri],
        "selected_basis_ordinals": ci.tolist(),
        "operand_sha256": hashlib.sha256(blob).hexdigest(),
        "witness_sha256": hashlib.sha256(witness).hexdigest(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operands", type=Path)
    parser.add_argument("labels", type=Path)
    parser.add_argument("exact_riemann_kernel", type=Path)
    parser.add_argument("minors", type=Path, nargs="+")
    args = parser.parse_args()
    data = operands(args.operands, args.labels, args.exact_riemann_kernel)
    print(json.dumps([verify(data, p) for p in args.minors], indent=2))
