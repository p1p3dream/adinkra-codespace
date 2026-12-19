#!/usr/bin/env python3
"""Check a selected square hook minor against the original matrix and its field."""

import argparse
import hashlib
import json
import struct
from pathlib import Path

from check_primal_cubic_stream_replay import PRIMES, require


def mul(a, b, p):
    x, y = a
    u, v = b
    return ((x * u - y * v) % p, (x * v + y * u) % p)


def determinant(matrix, p):
    det = (1, 0)
    for col in range(len(matrix)):
        pivot = next((i for i in range(col, len(matrix)) if any(matrix[i][col])), None)
        if pivot is None:
            return (0, 0)
        if pivot != col:
            matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
            det = tuple(-v % p for v in det)
        value = matrix[col][col]
        det = mul(det, value, p)
        re, im = value
        norm_inverse = pow((re * re + im * im) % p, -1, p)
        inverse = (re * norm_inverse % p, -im * norm_inverse % p)
        for row in range(col + 1, len(matrix)):
            factor = mul(matrix[row][col], inverse, p)
            if any(factor):
                for j in range(col + 1, len(matrix)):
                    x, y = mul(factor, matrix[col][j], p)
                    u, v = matrix[row][j]
                    matrix[row][j] = ((u - x) % p, (v - y) % p)
    return det


def check(matrix_path, witness_path):
    data = witness_path.read_bytes()
    require(len(data) >= 8, "missing witness header")
    p, size = struct.unpack_from("<2I", data)
    require(p in PRIMES and 1 <= size <= 77 and len(data) == 8 + 8 * size + 8 * size * size,
            "invalid witness shape")
    coordinates = list(struct.iter_unpack("<2I", data[8:8 + 8 * size]))
    cols, rows = zip(*coordinates)
    require(list(cols) == sorted(set(cols)) and len(set(rows)) == size, "invalid minor coordinates")
    minor = list(struct.iter_unpack("<2I", data[8 + 8 * size:]))
    require(all(x < p and y < p for x, y in minor), "noncanonical field data")
    with matrix_path.open("rb") as source:
        prime, nr, nc = struct.unpack("<3I", source.read(12))
        require(prime == p and nr in (25344, 109824, 135168) and size <= nc <= 77, "invalid matrix shape")
        ordinals = struct.unpack(f"<{nc}I", source.read(4 * nc))
        require(list(ordinals) == sorted(set(ordinals)) and all(c < 77 for c in ordinals), "invalid columns")
        require(matrix_path.stat().st_size == 12 + 4 * nc + 8 * nc * nr, "wrong matrix length")
        for i, row in enumerate(rows):
            require(row < nr, "minor row out of bounds")
            for j, col in enumerate(cols):
                source.seek(12 + 4 * nc + 8 * (row * nc + ordinals.index(col)))
                require(struct.unpack("<2I", source.read(8)) == minor[i * size + j],
                        "minor differs from original matrix")
    det = determinant([minor[i * size:(i + 1) * size] for i in range(size)], p)
    require(any(det), "singular minor")
    return {"prime": p, "rank_lower_bound": size, "determinant": det, "columns": cols,
            "minor_rows": rows, "witness_sha256": hashlib.sha256(data).hexdigest()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("witness", type=Path)
    args = parser.parse_args()
    print(json.dumps(check(args.matrix, args.witness), sort_keys=True))
