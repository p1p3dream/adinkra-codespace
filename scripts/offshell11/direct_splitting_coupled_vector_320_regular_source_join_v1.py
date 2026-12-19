#!/usr/bin/env python3
"""Sparse regular-superfield T320/L330 join on near-null source probes."""

from __future__ import annotations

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
DERIVATIVE = BASE / "coupled_vector_320_regular_dvr_derivatives_v1.json"
OUT = BASE / "coupled_vector_320_regular_source_join_v1.json"
PROBES = (((1, 3, 5, 7), 0),
          ((0, 2, 3, 4), 0x0000ffff),
          ((0, 1, 2, 3), 0xaaaaaaaa))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def integer(value):
    assert value.imag == 0 and value.real == int(value.real)
    return int(value.real)


def clean(values):
    return {key: value for key, value in values.items() if value}


def add(values, terms, scale):
    for key, value in terms.items():
        values[key] += scale * value


def projected_action(projected, mask, half):
    first = [regular.action(beta, mask, half) for beta in range(32)]
    out = defaultdict(int)
    for axis in range(11):
        for alpha in range(32):
            for beta in np.flatnonzero(projected[axis][alpha]):
                coefficient = integer(projected[axis][alpha, beta])
                for target, value in first[int(beta)].items():
                    out[(axis, alpha, target)] += coefficient * value
    return clean(out)


def scalar_action(b, mask, half):
    first = [regular.action(beta, mask, half) for beta in range(32)]
    out = defaultdict(int)
    for alpha in range(32):
        for beta in range(alpha + 1, 32):
            coefficient = int(b[alpha, beta])
            if coefficient:
                for middle, inner in first[beta].items():
                    for target, outer in regular.action(alpha, middle, half).items():
                        out[target] += coefficient * inner * outer
    return clean(out)


def divergence_action(b, mask, half):
    first = [regular.action(beta, mask, half) for beta in range(32)]
    out = defaultdict(int)
    for alpha in range(32):
        for beta in np.flatnonzero(b[alpha]):
            coefficient = int(b[alpha, beta])
            for middle, inner in first[int(beta)].items():
                for target, outer in regular.action(alpha, middle, half).items():
                    out[target] += coefficient * inner * outer
    return clean(out)


def coefficients(values, degree):
    rows = [defaultdict(int) for _ in range(degree + 1)]
    keys = set().union(*(set(v) for v in values))
    for key in keys:
        v0, v1, v2 = (row.get(key, 0) for row in values)
        if degree == 1:
            assert v2 == 2 * v1 - v0
            parts = (v0, v1 - v0)
        else:
            assert (v2 - 2 * v1 + v0) % 2 == 0
            vquadratic = (v2 - 2 * v1 + v0) // 2
            parts = (v0, v1 - v0 - vquadratic, vquadratic)
        for power, value in enumerate(parts):
            if value:
                rows[power][key] = value
    return [clean(row) for row in rows]


def at_minus_one(rows):
    out = defaultdict(int)
    for power, row in enumerate(rows):
        add(out, row, (-1) ** power)
    return clean(out)


def main():
    assert not OUT.exists()
    assert json.loads(DERIVATIVE.read_text())["passed"]
    g, c, _ = scalar.frame()
    gamma, metric = [g[0]], [1]
    for axis in range(1, 6):
        gamma.extend((g[axis] + g[axis + 5], g[axis] - g[axis + 5]))
        metric.extend((1, -1))
    dual = [c @ matrix @ (-c) for matrix in gamma]
    h0, h1 = -c @ g[1], -c @ g[6]
    reports = []
    for axes, mask in PROBES:
        b, raw = jet.matrices(gamma, c, metric, axes)
        projected, _ = jet.project(raw, dual, metric)
        assert np.array_equal(b.T, -b)
        targets, scalars = [], []
        for s in (0, 1, 2):
            half = h0 + s * h1
            target = projected_action(projected, mask, half)
            source = scalar_action(b, mask, half)
            divergence = divergence_action(b, mask, half)
            assert divergence == {key: 2 * value for key, value in source.items()}
            targets.append(target)
            scalars.append(source)
        tcoeff = coefficients(targets, 1)
        lcoeff = coefficients(scalars, 2)
        half = h0 - h1
        assert projected_action(projected, mask, half) == at_minus_one(tcoeff)
        assert scalar_action(b, mask, half) == at_minus_one(lcoeff)
        reports.append({
            "form_axes": list(axes),
            "regular_theta_mask": mask,
            "T320_nonzero_keys_by_s_power": [len(x) for x in tcoeff],
            "L330_nonzero_keys_by_s_power": [len(x) for x in lcoeff],
            "L330_coefficient_entries": [sorted([[key, value]
                                                   for key, value in x.items()])
                                           for x in lcoeff],
            "divergence_equals_two_L330": True,
            "s_minus_one_holdout": True,
        })
    # The vector-compensator map uses the same projected target tensor.
    raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
    raw[0] = c.astype(complex)
    vector_projected, _ = jet.project(raw, dual, metric)
    vector_masks = (0, 0x0000ffff)
    vector_reports = []
    for mask in vector_masks:
        values = [projected_action(vector_projected, mask, h0 + s * h1)
                  for s in (0, 1, 2)]
        coeff = coefficients(values, 1)
        assert projected_action(vector_projected, mask, h0 - h1) == at_minus_one(coeff)
        vector_reports.append({"regular_theta_mask": mask,
                               "P320_DV_nonzero_keys_by_s_power":
                               [len(x) for x in coeff]})
    result = {
        "schema": "coupled-vector-320-regular-source-join-v1",
        "passed": True,
        "momentum": "p(s)=v1+s*w1",
        "fourform_probes": reports,
        "vector_probes": vector_reports,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (DERIVATIVE, Path(regular.__file__),
                                      Path(jet.__file__), Path(scalar.__file__),
                                      Path(__file__))},
        "boundary": "Exact sparse regular-superfield T320/L330 and vector-map probes only. No complete coupled kernel, Fhat image, intrinsic Smith lattice or physical-head claim.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "T320_supports": [x["T320_nonzero_keys_by_s_power"]
                                        for x in reports],
                      "L330_supports": [x["L330_nonzero_keys_by_s_power"]
                                      for x in reports]}))


if __name__ == "__main__":
    main()
