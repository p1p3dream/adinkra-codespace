#!/usr/bin/env python3
"""Independent sparse-row rank and 10100 cyclic typing audit for grade14 partial11."""

from __future__ import annotations

import hashlib
import itertools
import json
import math
import struct
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = BASE / "actual-image-curvature-fourform-grade14-partial11-rank.json"
RUN = BASE / "curvature-fourform-grade14-geometric-stream-v1"
HOOK = BASE / "actual-image-curvature-fourform-grade14-q2-theta18-10100-hook.json"
OLD = BASE / "actual-image-a3-q1-theta18-hook-transverse-highest.bin"
OUT = BASE / "actual-image-curvature-fourform-grade14-partial11-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_sparse(path: Path, degree: int):
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0"
    cells, got_degree = struct.unpack_from("<II", blob, 8)
    assert cells == 1639960 and got_degree == degree
    cursor, result = 16, []
    for _ in range(4):
        n, = struct.unpack_from("<I", blob, cursor)
        cursor += 4
        values = {}
        for _ in range(n):
            k, v = struct.unpack_from("<Iq", blob, cursor)
            cursor += 12
            assert k < cells and v and k not in values
            values[k] = v
        result.append(values)
    assert cursor == len(blob)
    return result


def primitive(vector):
    lcm = math.lcm(*(x.denominator for x in vector))
    a = [int(x * lcm) for x in vector]
    gcd = math.gcd(*a)
    return [x // gcd for x in a]


def exact_kernel(rows, width):
    a = [[Fraction(x) for x in row] for row in rows]
    pivots, rank = [], 0
    for col in range(width):
        i = next((i for i in range(rank, len(a)) if a[i][col]), None)
        if i is None:
            continue
        a[rank], a[i] = a[i], a[rank]
        d = a[rank][col]
        a[rank] = [x / d for x in a[rank]]
        for i in range(len(a)):
            if i != rank and a[i][col]:
                v = a[i][col]
                a[i] = [x - v * y for x, y in zip(a[i], a[rank])]
        pivots.append(col)
        rank += 1
    out = []
    for free in range(width):
        if free in pivots:
            continue
        v = [Fraction(0)] * width
        v[free] = 1
        for i, p in enumerate(pivots):
            v[p] = -a[i][free]
        out.append(primitive(v))
    return rank, out


def all_rows(cols, operators):
    for op in operators:
        keys = sorted(set().union(*(c[op] for c in cols)))
        for k in keys:
            yield op, k, [c[op].get(k, 0) for c in cols]


def reverse32(mask):
    return int(f"{mask:032b}"[::-1], 2)


def cyclic_hook_check():
    hook = json.loads(HOOK.read_text())
    assert sha(OLD) == hook["old_a3_source_sha256"]
    old = OLD.read_bytes()
    assert old[:8] == b"P06Q1T2!"
    n, den = struct.unpack_from("<Iq", old, 8)
    assert den == 4 and len(old) == 20 + 12*n
    src = dict(struct.unpack_from("<Iq", old, 20 + 12*i) for i in range(n))
    divisor = math.gcd(*src.values())
    assert divisor == hook["source_numerator_gcd"] == 2
    payload = (BASE / hook["payload"]).read_bytes() if not hook["payload"].startswith("docs/") else (ROOT / hook["payload"]).read_bytes()
    assert sha(ROOT / hook["payload"]) == hook["payload_sha256"]
    assert payload[:8] == b"P06PSGH1"
    count, = struct.unpack_from("<I", payload, 8)
    assert count == len(src) == hook["source_support"]
    cuda = dict(struct.unpack_from("<Iq", payload, 12 + 12*i) for i in range(count))
    assert len(cuda) == count
    # For theta18, C/longest-Weyl contributes -prod sign(i) and the
    # top-cyclic CUDA bridge contributes another uniform -1.
    for mask, value in src.items():
        assert mask.bit_count() == 18
        new_mask = reverse32(mask) ^ 0xffffffff
        sign = -1 if sum((i & 21).bit_count() for i in range(32) if mask >> i & 1) & 1 else 1
        assert cuda[new_mask] == sign * (value // divisor)
    assert hook["cyclic_phase"] == [-1]
    return count


def main():
    p = json.loads(PRIMARY.read_text())
    assert p["passed"] and not p["complete_grade14"] and len(p["ordered_columns"]) == 11
    count = cyclic_hook_check()
    manifest = json.loads((BASE / "actual-image-curvature-fourform-grade14-regular-source-manifest.json").read_text())
    degrees = [x["formal_degree"] for x in manifest["geometric_calibration_columns"]] + [16, 14, 14]
    cols = [read_sparse(RUN / f"{name}.bin", degree)
            for name, degree in zip(p["ordered_columns"], degrees)]
    summary = {}
    for branch, op in (("plus", 1), ("minus", 2)):
        data = p["branches"][branch]
        c_witness = [x["row"] for x in data["C_witnesses"]]
        joint_witness = c_witness + [x["row"] for x in data["image_witnesses"]]
        c_rank, c_kernel = exact_kernel(c_witness, 11)
        joint_rank, joint_kernel = exact_kernel(joint_witness, 11)
        assert (c_rank, len(c_kernel), joint_rank, len(joint_kernel)) == (3, 8, 6, 5)
        assert c_kernel == data["C_integer_kernel_basis"]
        c_rows = joint_rows = 0
        for _, _, row in all_rows(cols, (op, 3)):
            assert all(sum(x * y for x, y in zip(row, v)) == 0 for v in c_kernel)
            c_rows += 1
        for _, _, row in all_rows(cols, (op, 3, 0)):
            assert all(sum(x * y for x, y in zip(row, v)) == 0 for v in joint_kernel)
            joint_rows += 1
        assert c_rows == data["C_rows_checked"] == 60612
        assert joint_rows == data["joint_rows_checked"] == 62888
        summary[branch] = {"constraint_rank": c_rank, "kernel_dim": len(c_kernel),
                           "joint_rank": joint_rank, "image_rank_on_kernel": joint_rank-c_rank,
                           "constraint_rows": c_rows, "joint_rows": joint_rows}
    report = {
        "schema": "p06-grade14-partial11-independent-audit-v1",
        "passed": True,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in (PRIMARY, HOOK, OLD)},
        "q2_10100_cyclic_all_mask_roundtrip": count,
        "regular_hook_field_identity": "At p=z, A=z wedge B with B transverse, i_p A=B, so the archived p tensor B hook field source is the regular U i_p longitudinal120 input; target Hom scale remains free.",
        "branches": summary,
        "scope": "Independent sparse ABI and all-row exact kernel/rank replay for 11 of 20 grade14 regular source columns. q2 theta18 10100 cyclic payload is independently checked on every mask against the old A3 transverse hook. Nine source channels remain; no complete grade14 or selector result.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT),
                      "hook_masks": count, "rank": summary}))


if __name__ == "__main__":
    main()
