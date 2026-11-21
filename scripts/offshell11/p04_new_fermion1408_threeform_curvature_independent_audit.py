#!/usr/bin/env python3
"""Independent exact check of the degree-one three-form curvature channel."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G
from p04_new_fermion1408_three_source_lambda import gauge_sources
import p04_new_fermion1408_threeform_curvature as producer

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
PRODUCER = BASE / "new_fermion1408_threeform_curvature.json"
OUT = BASE / "new_fermion1408_threeform_curvature_independent_audit.json"
PAIRS = tuple(itertools.combinations(range(11), 2))
TRIPLES = tuple(itertools.combinations(range(11), 3))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def oriented(values) -> tuple[tuple[int, ...] | None, int]:
    if len(set(values)) != len(values):
        return None, 0
    sign = -1 if sum(values[i] > values[j] for i in range(len(values))
                     for j in range(i + 1, len(values))) & 1 else 1
    return tuple(sorted(values)), sign


def differential(form: dict, axis: int) -> dict:
    result = defaultdict(int)
    for coordinates, coefficient in form.items():
        target, sign = oriented((axis,) + coordinates)
        if target is not None:
            result[target] += ETA[axis] * sign * coefficient
    return {key: value for key, value in result.items() if value}


def gamma_two(i: int, j: int, spin: int) -> tuple[int, int]:
    mid, sign1 = G[j][spin]
    target, sign2 = G[i][mid]
    return target, sign1 * sign2


def raw_source(form: dict, axis: int, spin: int) -> dict:
    result = defaultdict(int)
    for quad, value in differential(form, axis).items():
        for a, b in itertools.combinations(quad, 2):
            i, j = (x for x in quad if x not in (a, b))
            _, sign = oriented((i, j, a, b))
            target, gamma_sign = gamma_two(i, j, spin)
            result[a, b, target] += sign * gamma_sign * ETA[i] * ETA[j] * ETA[a] * ETA[b] * value
    return {key: value for key, value in result.items() if value}


def projector(raw: dict) -> dict:
    trace = defaultdict(int)
    for (a, b, spin), value in raw.items():
        target, sign = G[a][spin]
        trace[b, target] += sign * value
        target, sign = G[b][spin]
        trace[a, target] -= sign * value
    scalar = defaultdict(int)
    for (a, spin), value in trace.items():
        target, sign = G[a][spin]
        scalar[target] += sign * value
    numerator = defaultdict(int)
    for key, value in raw.items():
        numerator[key] += 180 * value
    for a, b in PAIRS:
        for (v, spin), value in trace.items():
            if v == b:
                target, sign = G[a][spin]
                numerator[a, b, target] -= 20 * ETA[a] * sign * value
            elif v == a:
                target, sign = G[b][spin]
                numerator[a, b, target] += 20 * ETA[b] * sign * value
        for spin, value in scalar.items():
            mid, s1 = G[b][spin]
            target, s2 = G[a][mid]
            numerator[a, b, target] += ETA[a] * ETA[b] * s1 * s2 * value
            mid, s1 = G[a][spin]
            target, s2 = G[b][mid]
            numerator[a, b, target] -= ETA[a] * ETA[b] * s1 * s2 * value
    return {key: Fraction(value, 180) for key, value in numerator.items() if value}


def return_coordinate(w: dict, charge: int, triple: tuple[int, int, int]) -> Fraction:
    def raw(i, a, b):
        if a == b:
            return Fraction(0)
        pair_sign = 1 if a < b else -1
        pair = (min(a, b), max(a, b))
        total = Fraction(0)
        for spin in range(32):
            mid, s1 = G[i][spin]
            target, s2 = C[mid]
            if target == charge:
                total += s1 * s2 * w.get((*pair, spin), 0)
        return ETA[a] * ETA[b] * pair_sign * total
    a, b, c = triple
    return raw(a, b, c) + raw(b, c, a) + raw(c, a, b)


def main() -> None:
    expected = json.loads(PRODUCER.read_text())
    assert expected["passed"]
    gauge_checks = 0
    for axis in range(11):
        for pair in PAIRS:
            gauge = differential({pair: 1}, axis)
            assert not differential(gauge, axis)
            for spin in (0, 17, 31):
                assert not raw_source(gauge, axis, spin)
                gauge_checks += 1
    assert gauge_checks == 1815
    joint_nonzero = 0
    joint_cells = 0
    for epsilon in range(32):
        for beta in range(32):
            _, form_gauge = gauge_sources(epsilon, beta)
            joint_nonzero += bool(form_gauge)
            joint_cells += len(form_gauge)
            assert all(0 in triple for triple in form_gauge)
            assert not differential(form_gauge, 0)
    assert (joint_nonzero, joint_cells) == (768, 4320)
    form = {(1, 2, 3): 1}
    raw = raw_source(form, 0, 0)
    projected = projector(raw)
    assert len(raw) == 6 and len(projected) == 55
    assert projected[0, 1, 1] == Fraction(7, 15)
    returned = return_coordinate(projected, 0, (1, 2, 3))
    assert returned == Fraction(-7, 5)
    assert producer.raw_curvature(form, 0, 0) == raw
    assert producer.projector(raw) == projected
    assert producer.return_form3(projected, 0)[1, 2, 3] == returned
    assert all(producer.covariance(form, 0, 0, generator)
               for generator in itertools.combinations(range(11), 2))
    assert all(producer.return_covariance(projected, 0, generator)
               for generator in itertools.combinations(range(11), 2))
    assert not producer.covariance({(0, 2, 7): 1}, 1, 17, (0, 3), False)
    assert not producer.return_covariance({(0, 2, 0): 1}, 0, (0, 1), False)
    report = {
        "schema": "p04-new-fermion1408-threeform-curvature-independent-audit-v1",
        "passed": True,
        "d_squared_gauge_checks": gauge_checks,
        "joint_KA_generators_checked": 1024,
        "nonzero_form165_X0_joint_gauge_generators": joint_nonzero,
        "form165_X0_joint_gauge_cells": joint_cells,
        "all_joint_form_gauge_curvatures_zero": True,
        "raw_source_support": len(raw),
        "projected_W_support": len(projected),
        "projected_first_coordinate": [0, 1, 1, str(projected[0, 1, 1])],
        "nongauge_return_123": str(returned),
        "covariance_checks_on_physical_input": 55,
        "return_covariance_checks_on_physical_output": 55,
        "index_variance": "p_cov=eta p_primal and A3 covariant; F4=p_cov wedge A3. The two contracted F4 slots are raised into Gamma^i Gamma^j, and the two output W slots are raised with eta_a eta_b. The return lowers W slots with eta_b eta_c before C Gamma_a cyclic projection.",
        "producer_sha256": sha(PRODUCER),
        "scope": "Exact degree-one source gauge invariance, including every displayed joint K_A generator in the form165-X0 projection at p=e0, and a nonzero A3 gauge-quotient return for one charge pair. Other auxiliary copies are set to zero in this source map. Return gauge graph, cross cancellation, chain-map closure and off-shell completion remain open."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
