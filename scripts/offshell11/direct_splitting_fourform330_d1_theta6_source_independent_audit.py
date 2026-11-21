#!/usr/bin/env python3
"""Independent R-J, exterior metric, and null-form assembly of sextic witness."""
from __future__ import annotations
import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts/offshell11"))
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta6_full_witness.json"
SOURCE = BASE / "theta6_full_witness_source.json.gz"
ABSTRACT = BASE / "theta6_intertwiners.json.gz"
LOWERING = BASE / "theta6_lowering.json"
OUT = BASE / "theta6_source_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parity(seq):
    if len(seq) != len(set(seq)):
        return 0
    return -1 if sum(seq[i] > seq[j] for i in range(len(seq))
                     for j in range(i + 1, len(seq))) & 1 else 1


def gaussian(z):
    a, b = int(round(z.real)), int(round(z.imag))
    assert complex(a, b) == z
    return a, b


def spinor_embedding():
    g, _, h = scalar.frame()
    phase = json.loads((ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json").read_text())["abstract_spinor_phase_from_physical"]
    charge = np.zeros((16, 16), dtype=complex)
    for i, (j, value) in enumerate(cd.charge_dual()[:16]):
        charge[j, i] = value
    phased = charge @ np.diag(phase)
    radical = phased @ charge
    active = g[6][16:, :16] @ radical
    result = []
    for matrix, offset in ((radical, 0), (active, 16)):
        part = []
        for source in range(16):
            entries = [(offset + target, complex(matrix[target, source]))
                       for target in range(16) if matrix[target, source]]
            assert len(entries) == 1
            part.append(entries[0])
        result.append(part)
    return result


def external_form(shape, branch):
    out = defaultdict(complex)
    for options in itertools.product(*(physical.vector_numerators(i) for i in shape)):
        axes = [2 + j for j, _ in options]
        coefficient = 1
        for _, value in options:
            coefficient *= value
        if branch == "36":
            options2 = [((0, 1, *axes), -1)]
        elif branch == "84p":
            options2 = [((0, *axes), 1), ((1, *axes), 1)]
        elif branch == "84n":
            options2 = [((0, *axes), 1), ((1, *axes), -1)]
        else:
            options2 = [(tuple(axes), 2)]
        for labels, scale in options2:
            sign = parity(labels)
            if sign:
                out[tuple(sorted(labels))] += sign * scale * coefficient
    return {key: value for key, value in out.items() if value}


def main():
    receipt = json.loads(PRIMARY.read_text())
    assert sha(SOURCE) == receipt["source_payload_sha256"]
    with gzip.open(ABSTRACT, "rt") as handle:
        modules = json.load(handle)["modules"]
    lower = json.loads(LOWERING.read_text())["modules"]
    spinor = spinor_embedding()
    branch_order = ("36", "84p", "84n", "126")
    index = 0
    reconstructed = defaultdict(complex)
    used = []
    for branch in branch_order:
        label = branch[:2] if branch.startswith("84") else branch
        degree = {"36": 2, "84p": 3, "84n": 3, "126": 4}[branch]
        shapes = list(itertools.combinations(range(9), degree))
        positions = {shape: i for i, shape in enumerate(shapes)}
        external = {shape: external_form(shape, branch) for shape in shapes}
        for copy, _ in enumerate(lower[label]["copy_labels"]):
            selected = next((x for x in receipt["source_columns"] if x[0] == index), None)
            if selected:
                _, scale, expected_support = selected
                column = defaultdict(complex)
                for shape in shapes:
                    opposite = tuple(sorted(8 - i for i in shape))
                    gram = (-1 if degree * (degree - 1) // 2 & 1 else 1)
                    for i in shape:
                        gram *= 4 if i == 4 else 2
                    assert 32 % gram == 0
                    inv = 32 // gram
                    for radial, active, numerator, denominator in modules[label][positions[opposite]][copy]:
                        mapped = [spinor[0][i] for i in radial] + [spinor[1][i] for i in active]
                        labels = [i for i, _ in mapped]
                        orient = parity(labels)
                        assert orient
                        coefficient = scale * inv * numerator / denominator * orient
                        for _, value in mapped:
                            coefficient *= value
                        mask = sum(1 << i for i in labels)
                        for form, value in external[shape].items():
                            column[(form, mask)] += coefficient * value
                column = {key: value for key, value in column.items() if value}
                assert len(column) == expected_support
                used.append([index, scale, len(column)])
                for key, value in column.items():
                    reconstructed[key] += value
            index += 1
    assert index == 105 and used == receipt["source_columns"]
    reconstructed = {key: gaussian(value) for key, value in reconstructed.items() if value}
    with gzip.open(SOURCE, "rt") as handle:
        saved = {(tuple(form), mask): (re, im)
                 for form, mask, re, im in json.load(handle)["rows"]}
    assert len(reconstructed) == len(saved) == receipt["source_support"]
    assert reconstructed == saved
    result = {"schema": "direct-splitting-fourform330-theta6-source-independent-audit-v1",
              "passed": True, "primary_sha256": sha(PRIMARY),
              "abstract_payload_sha256": sha(ABSTRACT), "source_payload_sha256": sha(SOURCE),
              "selected_channel_supports": used, "source_support": len(saved),
              "scope": "Independent all-cell R-J primal spinor map, inverse exterior metric, null-leg four-form, and six-column source assembly. Spin9 Lie covariance and P320/L330 action are separately tested."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(saved))


if __name__ == "__main__":
    main()
