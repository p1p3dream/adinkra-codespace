#!/usr/bin/env python3
"""Exact all-cell source and image screen for the q<=2 gravitino bridge."""

import hashlib
import json
import struct
from fractions import Fraction
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GAUGE = BASE / "psi-gauge-active-q2-stream-v1"
STREAM = BASE / "psi-transverse-144-stream-v1"
INPUTS = [
    GAUGE / "seven-column-rank.json",
    GAUGE / "seven-gauge-seal.json",
    GAUGE / "trace16-source-rank.json",
    BASE / "actual-image-psi-q2-inert-abstract-144.json",
    BASE / "actual-image-psi-q2-theta21-01001-144-lift.json",
    BASE / "actual-image-psi-q2-theta21-30001-144-sources.json",
    BASE / "actual-image-psi-q0-10001-144.json",
    BASE / "actual-image-psi-q1-theta19-01001-144plus-two-copy.json",
    BASE / "actual-image-psi-q1-theta19-01001-144minus-two-copy.json",
    ROOT / "cuda/p06_psi_transverse_144_stream_v1.cu",
]
gauge = json.loads(INPUTS[0].read_text())
trace = json.loads(INPUTS[2].read_text())
assert gauge["schema"] == "p06-psi-gauge-active-stream-rank-v1"
assert trace["passed"]
abstract = json.loads(INPUTS[3].read_text())
assert abstract["passed"] and abstract["targets"]["01001"]["field_central_z2_v1_e0_coefficient"] == 4


def load(chirality, name):
    stem = f"{chirality}-{name}"
    binary = STREAM / f"{stem}.bin"
    report = STREAM / f"{stem}.json"
    INPUTS.extend((binary, report))
    blob = binary.read_bytes()
    assert blob[:8] == b"P06GAV1\0" and struct.unpack_from("<I", blob, 8)[0] == 1555174
    assert struct.unpack_from("<I", blob, 12)[0] in (17, 19, 21)
    offset = 16
    out = []
    for _ in range(4):
        count = struct.unpack_from("<I", blob, offset)[0]
        offset += 4
        values = dict(struct.unpack_from("<Iq", blob, offset + 12 * i) for i in range(count))
        assert len(values) == count
        offset += 12 * count
        out.append(values)
    assert offset == len(blob)
    stats = json.loads(report.read_text())
    assert stats["passed"] and stats["matrix_cells"] == 1555174
    assert stats["target_weight"] == [3, 1, 1, 1, 1 if chirality == "plus" else -1]
    assert [len(column) for column in out] == [stats["image_nonzero"], *stats["membership_nonzero"]]
    return out


def primitive(vector):
    denominator = 1
    for item in vector:
        denominator = denominator * item.denominator // __import__("math").gcd(denominator, item.denominator)
    return [int(item * denominator) for item in vector], denominator


results = {}
for chirality in ("plus", "minus"):
    names = ("q0-10001", "q2-30001-1", "q2-30001-2", "q1-01001-1", "q2-01001")
    data = [load(chirality, name) for name in names]
    assert all(not column[1] and not column[2] for column in data)
    assert len(data[4][0]) == 335 and len(data[4][3]) == 54526
    side = {}
    for branch in ("C_plus", "C_minus"):
        active = gauge["branch_ranks"][branch]["integer_kernel_basis"]
        line = trace["results"]["16_plus"][branch]["integer_kernel"]
        coefficients = [sum(line[k] * active[k][i] for k in range(2)) for i in range(7)]
        physical = [Fraction(11, 2) * coefficients[0], Fraction(coefficients[5], 6),
                    Fraction(coefficients[6], 6), Fraction(2, 9) if chirality == "plus" else Fraction(-1, 9),
                    Fraction(1)]
        # The last two columns are free Hom parameters x and y. The first three
        # carry the fixed gauge/trace-survivor coefficients.
        n_cells = sorted(set().union(*(column[3] for column in data)))
        assert len(n_cells) == 54526
        rows = []
        for cell in n_cells:
            base = sum(physical[i] * data[i][3].get(cell, 0) for i in range(3))
            q1 = physical[3] * data[3][3].get(cell, 0)
            q2 = data[4][3].get(cell, 0)
            rows.append((cell, base, q1, q2))
        first = next(row for row in rows if row[2] or row[3])
        second = next(row for row in rows if row[2] * first[3] - first[2] * row[3])
        determinant = first[2] * second[3] - second[2] * first[3]
        assert determinant
        x = (-first[1] * second[3] + second[1] * first[3]) / determinant
        y = (-first[2] * second[1] + second[2] * first[1]) / determinant
        assert all(base + x * q1 + y * q2 == 0 for _, base, q1, q2 in rows)
        assert (x, y) == ({
            "C_plus": (Fraction(-61670794185, 2), Fraction(3663800140)),
            "C_minus": (Fraction(-530269785045, 2), Fraction(4857072220)),
        }[branch])
        source_weights, scale = primitive([*physical[:3], x * physical[3], y])
        assert scale == 2
        image = {}
        for cell in sorted(set().union(*(column[0] for column in data))):
            value = sum(source_weights[i] * data[i][0].get(cell, 0) for i in range(5))
            if value:
                image[cell] = value
        assert len(image) == 8791
        first_image = next(iter(image.items()))
        side[branch] = {
            "N_old_rank_two_pivot_cells": [first[0], second[0]],
            "N_old_pivot_determinant": str(determinant),
            "N_old_cells_checked": len(rows),
            "N_old_combined_nonzero": 0,
            "M_sigma_combined_nonzero": 0,
            "q1_01001_coefficient": str(x),
            "q2_01001_coefficient": str(y),
            "integer_source_scale": scale,
            "integer_source_weights": source_weights,
            "Fhat_nonzero": len(image),
            "Fhat_first_cell": first_image[0],
            "Fhat_first_value": str(first_image[1]),
            "Fhat_max_abs": str(max(abs(value) for value in image.values())),
        }
    results[chirality] = side

assert all(trace["results"][chirality][branch]["source_nullity"] == 1 and
           trace["results"][chirality][branch]["Fhat_image_nonzero"] == 360
           for chirality in ("16_plus", "16_minus") for branch in ("C_plus", "C_minus"))
report = {
    "schema": "p06-psi-q2-generic-nonnull-full320-source-rank-v1",
    "passed": True,
    "results": results,
    "gauge_sector": "Seven-column exact rank gives gauge kernel. All chosen active coefficients lie in that kernel.",
    "trace_sector": "Trace16 source rank yields the same one-dimensional survivor on both chiralities; Fhat has 360 nonzero cells per chirality.",
    "field_source_normalization": {
        "q0_10001_144": "11/2 times the saved q0 144 source",
        "q2_30001_144": "1/6 times each saved q2 144 source",
        "q1_01001_144_plus_minus": ["2/9", "-1/9"],
        "q2_01001_144": "Free Hom scale fixed by the nonzero L-wedge copy2 144+ source; opposite is +w5, since q2 is even in p",
    },
    "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in INPUTS},
    "scope": "Exact p=z source and image screen for both Spin10 144 chiralities, both C_sigma branches, with prior gauge and trace receipts. Subject to field-map covariance audit, this is a generic-nonnull component gravitino quotient injection into Fhat(C_sigma). It is not a supercharge chain map, null-momentum physical128 retention, off-shell closure, or irreducibility proof.",
}
target = STREAM / "full320-rank.json"
target.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
print(hashlib.sha256(target.read_bytes()).hexdigest())
