#!/usr/bin/env python3
"""Independent all-row corrected W320 quartic image and defect relations."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
import math
from collections import defaultdict
from fractions import Fraction
from functools import reduce
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta4_independent_audit as old
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta4_image.json"
OUT = BASE / "theta4_full_relation_independent_audit.json"
J_SIGNS = (1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primitive(values):
    denominator = math.lcm(*(x.denominator for x in values))
    integers = [int(x * denominator) for x in values]
    common = reduce(math.gcd, integers, 0)
    integers = [x // common for x in integers]
    if next(x for x in integers if x) < 0:
        integers = [-x for x in integers]
    return integers


def nullspace(rows, width):
    a = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    for col in range(width):
        pivot = next((i for i in range(len(pivots), len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        head = len(pivots)
        a[head], a[pivot] = a[pivot], a[head]
        scale = a[head][col]
        a[head] = [x / scale for x in a[head]]
        for i in range(len(a)):
            if i != head and a[i][col]:
                factor = a[i][col]
                a[i] = [x - factor * y for x, y in zip(a[i], a[head])]
        pivots.append(col)
        if head + 1 == len(a):
            break
    free = [j for j in range(width) if j not in pivots]
    basis = []
    for j in free:
        vector = [Fraction(0) for _ in range(width)]
        vector[j] = 1
        for i, col in enumerate(pivots):
            vector[col] = -a[i][j]
        basis.append(primitive(vector))
    return len(pivots), basis


def full_derivative(source, actions, dual, eta):
    raw = {}
    for (form, mask), coefficient in source.items():
        for beta in range(32):
            if not mask >> beta & 1:
                continue
            triple = mask ^ (1 << beta)
            if triple not in raw:
                raw[triple] = np.zeros((11, 32), dtype=complex)
            sign = -1 if (mask & ((1 << beta) - 1)).bit_count() & 1 else 1
            for a in form:
                raw[triple][a] += coefficient * sign * actions[form][a][:, beta]
    image = {}
    for mask, vector in raw.items():
        trace = sum((eta[a] * dual[a] @ vector[a] for a in range(11)),
                    np.zeros(32, dtype=complex))
        indices = tuple(i for i in range(32) if mask >> i & 1)
        for a in range(11):
            values = 11 * vector[a] - dual[a] @ trace
            for alpha, value in enumerate(values):
                if value:
                    real, imag = round(value.real), round(value.imag)
                    assert value == complex(real, imag)
                    image[(a, alpha, indices)] = (int(real), int(imag))
    return image


def rows_from_images(images):
    rows = defaultdict(lambda: [0] * len(images))
    for col, image in enumerate(images):
        for key, pair in image.items():
            for component, value in enumerate(pair):
                if value:
                    rows[(key, component)][col] = value
    return rows


def main():
    p = json.loads(PRIMARY.read_text())
    highest = json.loads(old.HIGHEST.read_text())
    with gzip.open(old.PAYLOAD, "rt") as handle:
        payload = json.load(handle)["modules"]
    g, c, gamma, eta, dual = old.frame()
    transported = old.spinor_transport(g, c)
    spinor = [[(transported[f][15 - i][0],
                transported[f][15 - i][1] * J_SIGNS[15 - i]) for i in range(16)]
              for f in range(2)]
    actions = old.u_matrices(gamma, c, eta)
    images = []
    support = []
    for branch in ("36", "84p", "84n", "126"):
        label = "84" if branch.startswith("84") else branch
        degree = {"36": 2, "84": 3, "126": 4}[label]
        external = list(itertools.combinations(range(9), degree))
        pairing = old.coeval(degree)
        physical = {ex: old.ext_physical(ex, branch) for ex in external}
        for j in range(highest["multiplicities"][label]):
            records = [x[j] for x in payload[label]]
            source = old.make_source(records, external, pairing, physical, spinor)
            image = full_derivative(source, actions, dual, eta)
            images.append(image)
            support.append(len(image))
            print("source", len(images), len(source), len(image), flush=True)
    assert support == p["derivative_image_support"]
    source_matrices = low.channel_sources(g, c, gamma[2:])
    old_receipt = json.loads(low.OUT.read_text())
    momentum = c @ g[1]
    defects = []
    for coefficients in old_receipt["kernel_basis"]:
        source = lift.source_matrices(source_matrices, coefficients)
        _, image = lift.defect(source, gamma, c, eta, dual, momentum)
        defects.append(image)
    assert [len(x) for x in defects] == p["defect_support"]
    all_images = images + defects
    all_rows = rows_from_images(all_images)
    selected = p["compact_rank_witness"]["rows"]
    selected_rows = []
    for a, alpha, indices, component in selected:
        selected_rows.append(all_rows[((a, alpha, tuple(indices)), component)])
    selected_rank, basis = nullspace(selected_rows, 32)
    assert selected_rank == 26 and len(basis) == 6
    failures = []
    for key, values in all_rows.items():
        for i, vector in enumerate(basis):
            if sum(x * y for x, y in zip(values, vector)):
                failures.append((str(key), i))
                break
        if failures:
            break
    assert not failures, failures[:1]
    assert len(all_rows) > 0
    source_relations = [v for v in basis if v[30] == v[31] == 0]
    assert len(source_relations) == 5
    defect_relation = next(v for v in basis if v[30] or v[31])
    assert any(defect_relation[:30])
    report = {
        "schema": "strict-fourform330-w320-theta4-full-relation-independent-audit-v1",
        "passed": True,
        "full_real_imag_target_rows": len(all_rows),
        "source_image_supports": support,
        "source_exact_rank": 25,
        "augmented_exact_rank": 26,
        "five_source_only_relations": source_relations,
        "one_defect_lift_relation": defect_relation,
        "all_six_compact_null_vectors_zero_on_every_full_row": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, old.HIGHEST, old.PAYLOAD, low.OUT, lift.OUT,
                          old.GAMMA, old.SCREEN)},
        "scope": "Independent all-row exact relations in the corrected Spin9-covariant theta4 source and theta3 W320 target. Exactly one theta2 defect combination is canceled at this first p-linear lift equation. Higher theta equations, C_sigma, Fhat and a complete superfield remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
