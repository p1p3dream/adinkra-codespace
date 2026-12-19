#!/usr/bin/env python3
"""Independent raw-derivative, projected symbol, and scalar action audit."""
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
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta6_full_witness.json"
SOURCE = BASE / "theta6_full_witness_source.json.gz"
L_SOURCE = BASE / "theta6_l_probe_basis_13.sparse.json.gz"
OUT = BASE / "theta6_full_witness_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(z):
    a, b = int(round(z.real)), int(round(z.imag))
    assert complex(a, b) == z
    return a, b


def action_tables(gamma, C, metric):
    tables = {}
    forms = {}
    for ext in itertools.combinations(range(11), 4):
        form = C.copy()
        for a in ext:
            form = form @ gamma[a]
        forms[ext] = form
        table = [[] for _ in range(32)]
        for slot, a in enumerate(ext):
            triple = C.copy()
            for b in ext:
                if b != a:
                    triple = triple @ gamma[b]
            triple *= metric[a] * (-1 if slot & 1 else 1)
            for beta in range(32):
                for alpha in range(32):
                    coefficient = triple[alpha, beta]
                    if coefficient:
                        table[beta].append((a, alpha, coefficient))
        tables[ext] = table
    return tables, forms


def main():
    receipt = json.loads(PRIMARY.read_text())
    assert receipt["passed"] and sha(SOURCE) == receipt["source_payload_sha256"]
    with gzip.open(SOURCE, "rt") as stream:
        source = json.load(stream)["rows"]
    assert len(source) == receipt["source_support"] == 471520
    g, C, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [C @ x @ (-C) for x in gamma]
    tables, fourforms = action_tables(gamma, C, metric)
    raw = defaultdict(complex)
    scalar_image = defaultdict(complex)
    for form, mask, real, imaginary in source:
        form = tuple(form)
        value = complex(real, imaginary)
        labels = [i for i in range(32) if mask >> i & 1]
        assert len(labels) == 6
        for slot, beta in enumerate(labels):
            mask5 = mask ^ (1 << beta)
            orient = -1 if slot & 1 else 1
            for a, alpha, coeff in tables[form][beta]:
                raw[(mask5, a, alpha)] += orient * value * coeff
        four = fourforms[form]
        for r in range(6):
            for s in range(r + 1, 6):
                coeff = four[labels[r], labels[s]]
                if coeff:
                    mask4 = mask ^ (1 << labels[r]) ^ (1 << labels[s])
                    scalar_image[mask4] += value * coeff * (-1 if (r + s - 1) & 1 else 1)
    assert len(raw) == receipt["projected_row_keys_visited"] == 677600
    by_mask = defaultdict(lambda: np.zeros((11, 32), dtype=complex))
    for (mask, a, alpha), value in raw.items():
        if value:
            by_mask[mask][a, alpha] = value
    nonzero = 0
    for vec in by_mask.values():
        trace = sum((metric[a] * dual[a] @ vec[a] for a in range(11)),
                    np.zeros(32, dtype=complex))
        for a in range(11):
            nonzero += int(np.count_nonzero(11 * vec[a] - dual[a] @ trace))
    assert nonzero == 0
    scalar_image = {mask: gaussian(value) for mask, value in scalar_image.items() if value}
    assert len(scalar_image) == receipt["L330_theta4_support"] == 120
    with gzip.open(L_SOURCE, "rt") as stream:
        saved = {mask: (re, im) for mask, re, im in json.load(stream)["rows"]}
    assert scalar_image == saved
    two = json.loads((BASE / "theta6_l_two_coordinate.json").read_text())
    assert two["targets"] == [417792, 245760]
    assert [scalar_image.get(mask, (0, 0)) for mask in two["targets"]] == [
        (384384, 0), (384384, 0)]
    assert two["selected_kernel_L_residuals"][13] == receipt["L330_two_scalar_coordinates"]
    assert receipt["L330_two_scalar_coordinates"] == [
        [[384384, 1], [0, 1]], [[384384, 1], [0, 1]]]
    result = {"schema": "direct-splitting-fourform330-theta6-full-witness-independent-audit-v1",
              "passed": True, "primary_sha256": sha(PRIMARY), "source_payload_sha256": sha(SOURCE),
              "source_support": len(source), "raw_derivative_coordinate_keys": len(raw),
              "projected_nonzero_coordinates": nonzero,
              "scalar_output_support": len(scalar_image),
              "independently_evaluated_scalar_coordinates": [
                  [mask, list(scalar_image.get(mask, (0, 0)))] for mask in two["targets"]],
              "scalar_output_sha256": sha(L_SOURCE),
              "two_scalar_coordinates": receipt["L330_two_scalar_coordinates"],
              "scope": "Full p=0 P320 symbol zero and nonzero L330 on the sealed sextic source. Source assembly and Lie covariance require separate audits. Generic-null theta7/theta8 lifting, C_sigma, Fhat, and physical head remain open."}
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(raw), len(scalar_image))


if __name__ == "__main__":
    main()
