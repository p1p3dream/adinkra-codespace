#!/usr/bin/env python3
"""Independent scalar functional on the corrected first-liftable theta2 line."""
from __future__ import annotations

import hashlib
import itertools
import json
from functools import reduce
from math import gcd
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
LOW = BASE / "null320_lowtype.json"
RELATION = BASE / "theta4_full_relation_independent_audit.json"
PRIMARY = BASE / "theta4_image.json"
OUT = BASE / "theta2_scalar_lift_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def primitive(a, b):
    common = gcd(a, b)
    x, y = a // common, b // common
    return (-x, -y) if x < 0 else (x, y)


def main():
    low_data = json.loads(LOW.read_text())
    rel = json.loads(RELATION.read_text())
    primary = json.loads(PRIMARY.read_text())
    assert low_data["passed"] and rel["passed"] and primary["passed"]
    assert low_data["kernel_dimension"] == 2
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    channels = low.channel_sources(g, c, h)
    values = []
    for channel in channels:
        total = 0j
        for forms, jet in channel:
            assert np.array_equal(jet.T, -jet)
            for form, coefficient in forms:
                matrix = c.copy()
                for axis in form:
                    matrix = matrix @ gamma[axis]
                total += coefficient * sum(matrix[a, b] * jet[a, b]
                                           for a in range(32) for b in range(a + 1, 32))
        assert total == int(total.real)
        values.append(int(total.real))
    assert values == [x[0] for x in low_data["L330_values"]]
    kernel = low_data["kernel_basis"]
    scalar_values = [sum(vector[j] * values[j] for j in range(10)) for vector in kernel]
    assert scalar_values == [2112, 6336]
    mixed = rel["one_defect_lift_relation"]
    tail = primitive(mixed[30], mixed[31])
    assert tail == (3, -1)
    liftable = (-3, 1)
    assert liftable[0] * scalar_values[0] + liftable[1] * scalar_values[1] == 0
    assert primitive(scalar_values[1], -scalar_values[0]) == (3, -1)
    assert primary["exact_rank"] == 26
    report = {
        "schema": "strict-fourform330-w320-theta2-scalar-lift-independent-audit-v1",
        "passed": True,
        "ten_channel_scalar_values": values,
        "two_theta2_kernel_scalar_values": scalar_values,
        "first_momentum_liftable_theta2_coefficients": list(liftable),
        "scalar_functional_kernel_coefficients": list(liftable),
        "kernels_equal": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (LOW, RELATION, PRIMARY, low.cd.GAMMA, low.cd.SCREEN)},
        "scope": "Within the ten Spin9-scalar theta2 channels and their complete corrected theta4 first-lift equation, every scalar-retaining theta2 kernel seed is obstructed; the unique liftable theta2 line has zero leading L330 scalar. Higher theta-leading sectors, subsequent equations, C_sigma, Fhat and full off-shell existence remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
