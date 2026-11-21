#!/usr/bin/env python3
"""Independent exact all-cell audit of the q2 full-320 nonnull source map."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAUGE = BASE / "psi-gauge-active-q2-stream-v1"
TRANSVERSE = BASE / "psi-transverse-144-stream-v1"
OUT = BASE / "actual-image-psi-q2-full320-independent-audit.json"
GAUGE_NAMES = ("q0-1", "q0-2", "q0-3", "q1-symmetric", "spinor", "q2-30001-1", "q2-30001-2")
TRANSVERSE_NAMES = ("q0-10001", "q2-30001-1", "q2-30001-2", "q1-01001-1", "q1-01001-2", "q2-01001")
EXPECTED = {
    "C_plus": (Fraction(-61670794185, 2), 3663800140),
    "C_minus": (Fraction(-530269785045, 2), 4857072220),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_stream(path, cells):
    blob = path.read_bytes()
    assert blob[:8] == b"P06GAV1\0" and struct.unpack_from("<I", blob, 8)[0] == cells
    offset = 16
    channels = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, offset)[0]
        offset += 4
        entries = {}
        previous = -1
        for _ in range(count):
            cell, value = struct.unpack_from("<Iq", blob, offset)
            offset += 12
            assert previous < cell < cells and value
            entries[cell] = value
            previous = cell
        channels.append(entries)
    assert offset == len(blob)
    return channels


def read_source(path):
    blob = path.read_bytes()
    assert blob[:8] == b"P06PSGH1"
    n = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12*n
    result = dict(struct.unpack_from("<Iq", blob, 12 + 12*i) for i in range(n))
    assert len(result) == n
    return result


def det3(rows):
    a, b, c = rows
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
            - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))


def trace_check(gauge_receipt, trace_receipt, inputs):
    result = {}
    for chirality, prefix, factors, inert in (
        ("16_plus", "", (-1, 10, 10, 0, 0, -1, -1), 1),
        ("16_minus", "opposite-", (1, -10, -10, 0, 0, 1, 1), -1),
    ):
        streams = []
        for name in GAUGE_NAMES:
            path = GAUGE / f"{prefix}{name}.bin"
            streams.append(read_stream(path, 2400846))
            inputs[path.relative_to(ROOT).as_posix()] = sha(path)
        result[chirality] = {}
        for branch, membership in (("C_plus", 1), ("C_minus", 2)):
            active = gauge_receipt[chirality]["branch_ranks"][branch]["integer_kernel_basis"]
            recorded = trace_receipt["results"][chirality][branch]
            kernel = recorded["integer_kernel"]
            assert len(kernel) == 4

            def row(channel, cell):
                values = [stream[channel].get(cell, 0) for stream in streams]
                return [sum(active[i][j]*factors[j]*values[j] for j in range(7))
                        for i in range(2)] + [inert*values[3], inert*values[4]]

            cells = set().union(*(stream[membership] for stream in streams),
                                *(stream[3] for stream in streams))
            assert len(cells) == 58370
            assert all(sum(a*b for a, b in zip(row(channel, cell), kernel)) == 0
                       for channel in (membership, 3) for cell in cells)
            pivots = recorded["pivot_rows"]
            assert det3([p["values"][:3] for p in pivots]) != 0
            image_cells = set().union(*(stream[0] for stream in streams))
            image = {cell: sum(a*b for a, b in zip(row(0, cell), kernel))
                     for cell in image_cells}
            image = {cell: value for cell, value in image.items() if value}
            assert len(image) == recorded["Fhat_image_nonzero"] == 360
            assert min(image.items()) == (recorded["Fhat_first_cell"], recorded["Fhat_first_value"])
            result[chirality][branch] = {"source_rows_zero": len(cells),
                                         "source_rank_three_minor": det3([p["values"][:3] for p in pivots]),
                                         "Fhat_nonzero": len(image),
                                         "Fhat_first": list(min(image.items()))}
    for branch in EXPECTED:
        assert trace_receipt["results"]["16_plus"][branch]["integer_kernel"] == \
               trace_receipt["results"]["16_minus"][branch]["integer_kernel"]
    return result


def transverse_check(gauge_receipt, trace_receipt, inputs):
    result = {}
    for chirality in ("plus", "minus"):
        streams = {}
        for name in TRANSVERSE_NAMES:
            path = TRANSVERSE / f"{chirality}-{name}.bin"
            streams[name] = read_stream(path, 1555174)
            inputs[path.relative_to(ROOT).as_posix()] = sha(path)
        assert all(not streams[name][channel] for name in streams for channel in (1, 2))
        result[chirality] = {}
        q1_factor = 4 if chirality == "plus" else -2
        for branch in EXPECTED:
            active = gauge_receipt["16_plus"]["branch_ranks"][branch]["integer_kernel_basis"]
            trace = trace_receipt["results"]["16_plus"][branch]["integer_kernel"]
            coefficients = [sum(trace[i]*active[i][j] for i in range(2)) for j in range(7)]

            def row(channel, cell):
                s = (99*coefficients[0]*streams["q0-10001"][channel].get(cell, 0)
                     + 3*coefficients[5]*streams["q2-30001-1"][channel].get(cell, 0)
                     + 3*coefficients[6]*streams["q2-30001-2"][channel].get(cell, 0))
                q1 = q1_factor*streams["q1-01001-1"][channel].get(cell, 0)
                q2 = 18*streams["q2-01001"][channel].get(cell, 0)
                return s, q1, q2

            cells = sorted(set().union(*(stream[3] for stream in streams.values())))
            assert len(cells) == 54526
            pivot_cells = (5363, 154126) if chirality == "plus" else (32142, 36570)
            first, second = (row(3, cell) for cell in pivot_cells)
            determinant = first[1]*second[2] - second[1]*first[2]
            assert determinant
            x = Fraction(-first[0]*second[2] + second[0]*first[2], determinant)
            y = Fraction(-first[1]*second[0] + second[1]*first[0], determinant)
            assert (x, y) == EXPECTED[branch]
            assert all(a + x*b + y*c == 0 for a, b, c in (row(3, cell) for cell in cells))
            image_cells = set().union(*(stream[0] for stream in streams.values()))
            image = {cell: (lambda a,b,c: a+x*b+y*c)(*row(0, cell)) for cell in image_cells}
            image = {cell: value for cell, value in image.items() if value}
            assert len(image) == 8791
            result[chirality][branch] = {
                "N_old_rows_zero": len(cells), "M_plus_M_minus_zero": True,
                "pivot_cells": pivot_cells, "pivot_minor": determinant,
                "q1_copy1_coefficient": str(x), "q2_01001_coefficient": str(y),
                "Fhat_nonzero": len(image), "Fhat_first": [min(image), str(image[min(image)])],
            }
    for branch in EXPECTED:
        assert (result["plus"][branch]["q1_copy1_coefficient"],
                result["plus"][branch]["q2_01001_coefficient"]) == \
               (result["minus"][branch]["q1_copy1_coefficient"],
                result["minus"][branch]["q2_01001_coefficient"])
    return result


def main():
    inputs = {}
    receipts = {}
    for chirality, prefix in (("16_plus", ""), ("16_minus", "opposite-")):
        path = GAUGE / f"{prefix}seven-column-rank.json"
        inputs[path.relative_to(ROOT).as_posix()] = sha(path)
        receipts[chirality] = json.loads(path.read_text())
    path = GAUGE / "trace16-source-rank.json"
    inputs[path.relative_to(ROOT).as_posix()] = sha(path)
    trace = json.loads(path.read_text())
    trace_result = trace_check(receipts, trace, inputs)
    transverse_result = transverse_check(receipts, trace, inputs)

    source_equality = {}
    for chirality in ("plus", "minus"):
        path_a = BASE / f"actual-image-psi-q2-theta21-01001-144{chirality}.bin"
        path_b = BASE / f"actual-image-psi-q2-theta21-01001-144{chirality}-copy1.bin"
        a, b = read_source(path_a), read_source(path_b)
        assert len(a) == len(b) == 7150 and all(b.get(mask) == -value for mask, value in a.items())
        inputs[path_a.relative_to(ROOT).as_posix()] = sha(path_a)
        inputs[path_b.relative_to(ROOT).as_posix()] = sha(path_b)
        source_equality[chirality] = {"support": len(a), "abstract_PBW_equals_negative_L_wedge": True,
                                      "L_wedge_sha256": sha(path_a), "abstract_PBW_sha256": sha(path_b)}
    for path in (BASE / "actual-image-psi-q2-inert-abstract-144.json",
                 BASE / "actual-image-psi-q2-theta21-01001-144-lift.json",
                 BASE / "actual-image-psi-q2-theta21-inert-144-sources.json"):
        inputs[path.relative_to(ROOT).as_posix()] = sha(path)
    abstract = json.loads((BASE / "actual-image-psi-q2-inert-abstract-144.json").read_text())
    assert abstract["targets"]["01001"]["field_central_z2_v1_e0_coefficient"] == 4
    report = {
        "schema": "p06-psi-q2-full320-independent-all-cell-audit-v1", "passed": True,
        "input_sha256": inputs, "trace16": trace_result, "transverse144": transverse_result,
        "q2_01001_source_equality": source_equality,
        "field_nonzero_canary": "The unique abstract 01001 D5 144+ highest has coefficient 4 at z^2 v1 e0.",
        "normalization": "Physical common scale 18: q0 10001 factor 99, q2 30001 factor 3, q1 01001 factors +4/-2, q2 inert 01001 factor 18. The same x,y solve both 144 chiralities.",
        "scope": "Exact reference nonnull p=z component source and Fhat test through q2. No generic-null physical128, full32 chain map, origin regularity or off-shell theorem.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
