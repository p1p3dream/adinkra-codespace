#!/usr/bin/env python3
"""Independent h-block join and raw null-rotation audit for the grade24 source."""
from __future__ import annotations

import hashlib
import json
import runpy
import struct
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
NULL_SCRIPT = ROOT / "scripts/offshell11/p06_curvature_fourform_grade24_null84_scalar_gate.py"
NULL_RECEIPT = BASE / "actual-image-curvature-fourform-grade24-null84-scalar-gate.json"
PREFLIGHT = BASE / "actual-image-curvature-fourform-grade24-selector-weight-preflight.json"
PAYLOAD = BASE / "actual-image-curvature-fourform-grade24-selector-weight-preflight.bin"
OUT = BASE / "actual-image-curvature-fourform-grade24-selector-weight-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def group_bytes(group: dict[int, int]) -> bytes:
    return b"".join(struct.pack("<Iq", mask, value) for mask, value in sorted(group.items()))


def wedge(a: dict[tuple[int, ...], dict[int, Fraction]],
          b: dict[tuple[int, ...], dict[int, Fraction]]) -> dict[tuple[int, ...], dict[int, Fraction]]:
    out: dict[tuple[int, ...], dict[int, Fraction]] = {}
    for x, px in a.items():
        for y, py in b.items():
            if len(set(x + y)) != len(x) + len(y):
                continue
            z = tuple(sorted(x + y))
            sg = -1 if sum(i > j for i in x for j in y) % 2 else 1
            for dx, cx in px.items():
                for dy, cy in py.items():
                    d = out.setdefault(z, {})
                    d[dx + dy] = d.get(dx + dy, Fraction()) + sg * cx * cy
    return {word: {j: c for j, c in poly.items() if c} for word, poly in out.items()
            if any(poly.values())}


def line(label: int, coefficient: Fraction = Fraction(1), degree: int = 0):
    return {(label,): {degree: coefficient}}


def main() -> None:
    sys.path.insert(0, str(NULL_SCRIPT.parent))
    source = runpy.run_path(str(NULL_SCRIPT))
    jets = source["source_jets"]
    null = json.loads(NULL_RECEIPT.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    assert null["passed"] and preflight["passed"]
    assert [len(x) for x in jets] == [364, 560, 16]

    groups: dict[int, dict[int, int]] = {}
    components: dict[int, list[tuple[int, int, int]]] = {}
    for j, jet in enumerate(jets):
        degrees: dict[int, dict[int, int]] = {}
        for mask, value in jet.items():
            n = (mask & 65535).bit_count()
            degrees.setdefault(n, {})[mask] = value
        for n, part in sorted(degrees.items()):
            h = 2*j+n
            block = groups.setdefault(h, {})
            for mask, value in part.items():
                block[mask] = block.get(mask, 0) + value
                if not block[mask]:
                    del block[mask]
            components.setdefault(h, []).append((j, n, len(part)))
    assert sorted(groups) == [3, 5, 7]
    assert [len(groups[h]) for h in (3, 5, 7)] == [378, 184, 378]
    assert [components[h] for h in (3, 5, 7)] == [
        [(0, 3, 364), (1, 1, 14)],
        [(1, 3, 182), (2, 1, 2)],
        [(1, 5, 364), (2, 3, 14)],
    ]
    assert all((mask & 65535).bit_count() & 1 for block in groups.values() for mask in block)
    assert [(len(groups[h]), max(abs(v) for v in groups[h].values()),
             hashlib.sha256(group_bytes(groups[h])).hexdigest()) for h in (3, 5, 7)] == [
                 (entry["terms"], entry["max_abs"], entry["sha256"])
                 for entry in preflight["source_weight_blocks"]]
    payload = PAYLOAD.read_bytes()
    cursor = 8
    assert payload[:8] == b"P06A4H01"
    for h in (3, 5, 7):
        got_h, count = struct.unpack_from("<II", payload, cursor)
        cursor += 8
        assert (got_h, count) == (h, len(groups[h]))
        block = group_bytes(groups[h])
        assert payload[cursor:cursor+len(block)] == block
        cursor += len(block)
    assert cursor == len(payload) and sha(PAYLOAD) == preflight["payload_sha256"]

    # Independent exterior and stabilizer check in a five-dimensional subspace:
    # labels 0=k, 1=n, 2=e_i, 3=e_j, 4=e_l, with g(k,n)=1.
    p = {**line(0), **line(1, Fraction(1, 2), 1)}
    a = {**line(0), **line(1, Fraction(-1, 2), 1)}
    ei, ej, el = line(2), line(3), line(4)
    b = wedge(wedge(ei, ej), el)
    g = wedge(p, b)
    jg = wedge(wedge(wedge(p, a), ej), el)
    assert g and jg == {(0, 1, 3, 4): {1: Fraction(-1)}}
    # J_(a,ei)(p)=a g(ei,p)-ei g(a,p)=0, and J_(a,ei)(ei)=a.
    pairing_ap = Fraction(1, 2) + Fraction(-1, 2)
    assert pairing_ap == 0
    doubled = {degree: 4*coefficient for degree, coefficient in jg[(0,1,3,4)].items()}
    assert doubled == {1: -4} and preflight["null_rotation_exact_polynomial_canary"] == [0, -4, 0]

    audit = {
        "schema": "p06-grade24-selector-weight-independent-audit-v1",
        "passed": True,
        "h_block_sizes": {str(h): len(groups[h]) for h in (3,5,7)},
        "h_block_components": {str(h): components[h] for h in (3,5,7)},
        "payload_byte_match": True,
        "raw_null_rotation": "For J_(a,ei) with a=k-(s/2)n and p=k+(s/2)n, Jp=0 and J(p wedge ei wedge ej wedge el)=-s k wedge n wedge ej wedge el. Fourfold doubled normalization has coefficient -4s.",
        "scope": "This independently replays source h grouping and raw null-rotation divisibility only. It does not solve F(1) radical preimages, corrected null rotations, or selector membership.",
        "input_sha256": {str(x.relative_to(ROOT)): sha(x) for x in (NULL_SCRIPT, NULL_RECEIPT, PREFLIGHT, PAYLOAD)},
    }
    OUT.write_text(json.dumps(audit, sort_keys=True, indent=2) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
