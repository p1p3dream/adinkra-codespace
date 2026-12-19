#!/usr/bin/env python3
"""Independent forward sparse-D audit of the second defect's 88 coordinates."""

from __future__ import annotations

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_regular_dvr_derivatives_v1 as regular
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
V = BASE / "coupled_vector_320_regular_first_lift_v_manifest_v1.json"
W = BASE / "coupled_vector_320_regular_first_lift_manifest_v1.json"
DEFECT = BASE / "coupled_vector_320_regular_second_defect_lowtype_v1.json"
FRAME = BASE / "coupled_vector_320_theta5_target_pivots_v1.json"
OUT = BASE / "coupled_vector_320_regular_second_defect_forward_audit_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value):
    re, im = int(value.real), int(value.imag)
    assert value == complex(re, im)
    return [re, im]


def main():
    assert not OUT.exists()
    vr, wr, defect, frame = [json.loads(p.read_text())
                             for p in (V, W, DEFECT, FRAME)]
    assert all(x["passed"] for x in (vr, wr, defect, frame))
    masks = {int(row["physical_mask"])
             for row in frame["paired_physical_rows"]}
    eligible = {mask ^ (1 << bit) for mask in masks
                for bit in range(32) if mask & (1 << bit)}
    query = defaultdict(list)
    for rowid, row in enumerate(frame["paired_physical_rows"]):
        mask = int(row["physical_mask"])
        for flat, re, im in row["covector"]:
            axis, alpha = divmod(int(flat), 32)
            query[mask].append((rowid, axis, alpha, complex(re, im)))
    assert len(query) == 34
    source = []
    payloads = []
    for family, receipt in enumerate((vr, wr)):
        path = ROOT / receipt["payload"]
        assert sha(path) == receipt["payload_sha256"]
        payloads.append(path)
        for kind, axes, mask, re, im in json.loads(
                gzip.decompress(path.read_bytes())):
            if int(mask) in eligible:
                source.append((family, kind,
                               tuple(axes) if kind == "form" else int(axes),
                               int(mask), complex(re, im)))
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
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

    reports = []
    for s in (2, -1):
        half = -c @ (g[1] + s * g[6])
        actual = [0j] * 88
        hits = 0
        for family, kind, axes, mask, coefficient in source:
            scale = 1 if family == 0 else 2 * s
            if not scale:
                continue
            p = projection(kind, axes)
            for beta in range(32):
                for target, derivative in regular.action(beta, mask,
                                                         half).items():
                    if target not in query:
                        continue
                    for rowid, axis, alpha, covector in query[target]:
                        entry = p[axis][alpha, beta]
                        if entry:
                            actual[rowid] += (scale * coefficient * derivative
                                              * entry * covector)
                            hits += 1
        for rowid, value in enumerate(actual):
            expected = sum(complex(*defect[
                "rows_gaussian_integer_scale_5760"][rowid][power]) *
                s ** power for power in range(3))
            assert gaussian(value) == gaussian(expected), (
                s, rowid, value, expected)
        reports.append({"s": s, "source_terms_after_mask_filter":
                        len(source), "forward_query_hits": hits,
                        "all_88_invariant_coordinates_match": True})
    result = {
        "schema": "coupled-vector-320-regular-second-defect-forward-audit-v1",
        "passed": True,
        "query_target_masks": len(masks),
        "eligible_source_masks": len(eligible),
        "holdouts": reports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (V, W, DEFECT, FRAME, *payloads,
                                      Path(regular.__file__),
                                      Path(jet.__file__),
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Forward regular-D audit of the 88 invariant coordinates at two transverse holdouts. Full-target promotion uses equivariance and frame injectivity; no complete source or Fhat image is claimed.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "holdouts": reports}))


if __name__ == "__main__":
    main()
