#!/usr/bin/env python3
"""Exact 88-coordinate second-order defect polynomial from regular sources."""

from __future__ import annotations

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
V = BASE / "coupled_vector_320_regular_first_lift_v_manifest_v1.json"
W = BASE / "coupled_vector_320_regular_first_lift_manifest_v1.json"
POLY = BASE / "coupled_vector_320_regular_first_lift_polynomial_v1.json"
FRAME = BASE / "coupled_vector_320_theta5_target_pivots_v1.json"
COKERNEL = BASE / "coupled_vector_320_theta6_cokernel_covector_v1.json"
ARCHIVE = BASE / "coupled_vector_320_theta2_second_defect_sparse_v1.json.gz"
OUT = BASE / "coupled_vector_320_regular_second_defect_lowtype_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def integer(value):
    re, im = int(value.real), int(value.imag)
    assert value == complex(re, im)
    return [re, im]


def load_source(receipt):
    path = ROOT / receipt["payload"]
    assert sha(path) == receipt["payload_sha256"]
    by_mask = defaultdict(list)
    for kind, axes, mask, re, im in json.loads(gzip.decompress(path.read_bytes())):
        axes = tuple(axes) if kind == "form" else int(axes)
        by_mask[int(mask)].append((kind, axes, complex(re, im)))
    return by_mask, path


def main():
    assert not OUT.exists()
    vr, wr, poly = [json.loads(path.read_text()) for path in (V, W, POLY)]
    frame, cokernel = [json.loads(path.read_text())
                       for path in (FRAME, COKERNEL)]
    assert all(x["passed"] for x in (vr, wr, poly, frame, cokernel))
    assert vr["source_scale"] == 5760 and wr["source_scale"] == 2880
    sources = []
    payloads = []
    for receipt in (vr, wr):
        data, path = load_source(receipt)
        sources.append(data)
        payloads.append(path)
    old = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    assert old["integer_scale"] == 5760
    old_rows = {(int(a), int(alpha), int(mask)): (int(re), int(im))
                for a, alpha, mask, re, im in old["rows"]}
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
    hv, hw = -c @ g[1], -c @ g[6]
    projection_cache = {}

    def projection(kind, axes):
        key = kind, axes
        if key not in projection_cache:
            if kind == "form":
                _, raw = jet.matrices(gamma, c, metric, axes)
            else:
                raw = [np.zeros((32, 32), dtype=complex)
                       for _ in range(11)]
                raw[axes] = c.astype(complex)
            projection_cache[key] = jet.project(raw, dual, metric)[0]
        return projection_cache[key]

    def query(axis, alpha, mask):
        values = [0j, 0j, 0j]
        bits = [bit for bit in range(32) if mask & (1 << bit)]
        assert len(bits) == 5
        for rho in bits:
            source_mask = mask ^ (1 << rho)
            wedge_sign = -1 if (source_mask & ((1 << rho) - 1)).bit_count() & 1 else 1
            for family, records in enumerate(sources):
                for kind, axes, coefficient in records.get(source_mask, ()):
                    p = projection(kind, axes)[axis][alpha]
                    for beta in np.flatnonzero(hv[:, rho]):
                        value = coefficient * wedge_sign * p[beta] * int(hv[beta, rho])
                        values[family] += (2 if family else 1) * value
                    for beta in np.flatnonzero(hw[:, rho]):
                        value = coefficient * wedge_sign * p[beta] * int(hw[beta, rho])
                        values[family + 1] += (2 if family else 1) * value
        return tuple(values)

    coordinates = {}
    queried = 0
    for row in frame["paired_physical_rows"]:
        mask = int(row["physical_mask"])
        for flat, _, _ in row["covector"]:
            axis, alpha = divmod(int(flat), 32)
            key = axis, alpha, mask
            if key not in coordinates:
                values = query(*key)
                archived = old_rows.get(key, (0, 0))
                assert integer(values[0]) == [-archived[0], -archived[1]], (
                    key, integer(values[0]), archived)
                coordinates[key] = values
                queried += 1
    assert len(frame["paired_physical_rows"]) == 88
    rows = []
    for row in frame["paired_physical_rows"]:
        mask = int(row["physical_mask"])
        values = [0j, 0j, 0j]
        for flat, wrt, wit in row["covector"]:
            axis, alpha = divmod(int(flat), 32)
            target = coordinates[(axis, alpha, mask)]
            for power in range(3):
                values[power] += complex(wrt, wit) * target[power]
        rows.append([integer(value) for value in values])
    response = []
    for power in range(3):
        value = sum(weight * complex(*row[power])
                    for weight, row in zip(cokernel["primitive_covector"], rows))
        response.append(integer(value))
    result = {
        "schema": "coupled-vector-320-regular-second-defect-lowtype-v1",
        "passed": True,
        "momentum": "p=t(v1+s*w1)",
        "source_first_correction": "U4(s)=(V+2*s*W)/5760",
        "second_defect_powers": [0, 1, 2],
        "complete_invariant_target_rows": 88,
        "unique_raw_target_cells_queried": queried,
        "s_zero_raw_cell_matches_negative_archived_full_defect": True,
        "rows_gaussian_integer_scale_5760": rows,
        "primitive_cokernel_response_by_s_power": response,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (V, W, POLY, *payloads, FRAME,
                                      COKERNEL, ARCHIVE, Path(jet.__file__),
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Complete Spin9-invariant theta-five coordinate screen for the fixed first-order source. A zero cokernel shows existence of theta-six corrections in this invariant slice; a nonzero response for this fixed representative would not exclude alternative first lifts. No full coupled kernel or Fhat image.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "queried": queried,
                      "response": response}))


if __name__ == "__main__":
    main()
