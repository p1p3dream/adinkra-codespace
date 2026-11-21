#!/usr/bin/env python3
"""Test all physical first-jet W1408 source kernels against the old overlap."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from certify_charge_channel_basis import product
import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_old_intersection_exact_v1 import (
    gamma_traceless_spatial, wedge_gamma,
)
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns
from p04_new_fermion1408_hook429_probe_v2 import projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
SCREEN = BASE / "w1408_nonold_source_screen_v1.json"
INTERSECTION = BASE / "w1408_old_intersection_exact_v1.json"
OUT = BASE / "w1408_source_old_overlap_kernel_v1.json"
PAIRS = list(itertools.combinations(range(11), 2))
KERNEL = {
    "form1": (1,),
    "form2": (1, 1),
    "form3": (1, 1, 0),
    "hook1": (1,),
    "hook2": (1, 1, 0),
    "hook3": (1, 1, 0, 0),
}
GAMMA0_INVERSE = {target: (spin, sign)
                  for spin, (target, sign) in enumerate(gate.G[0])}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_overlap(w):
    scaled = {}
    for key, value in w.items():
        numerator = 180 * value
        assert numerator.denominator == 1
        if numerator:
            scaled[key] = int(numerator)
    temporal = defaultdict(int)
    for (a, b, spin), value in scaled.items():
        if a == 0:
            source_spin, sign = GAMMA0_INVERSE[spin]
            temporal[b, source_spin] += sign * value
    trace = defaultdict(int)
    for (axis, spin), value in temporal.items():
        target, sign = gate.G[axis][spin]
        trace[target] += sign * value
    if any(trace.values()):
        return False, ("trace", next((k, v) for k, v in trace.items() if v))
    expected = defaultdict(int)
    for a, b in itertools.combinations(range(1, 11), 2):
        for spin in range(32):
            value = temporal.get((b, spin), 0)
            if value:
                target, sign = gate.G[a][spin]
                expected[a, b, target] += value * sign
            value = temporal.get((a, spin), 0)
            if value:
                target, sign = gate.G[b][spin]
                expected[a, b, target] -= value * sign
    for key in set(expected) | {
            key for key in scaled if key[0] != 0}:
        difference = 8 * scaled.get(key, 0) - expected.get(key, 0)
        if difference:
            return False, ("spatial", key, difference)
    return True, None


def main():
    assert not OUT.exists()
    span = json.loads(SPAN.read_text())
    screen = json.loads(SCREEN.read_text())
    intersection = json.loads(INTERSECTION.read_text())
    assert all(item["passed"] for item in (span, screen, intersection))
    assert intersection["old_BF_W1408_intersection_exact_dimension"] == 288
    # On the 320 generators spanning the 288-dimensional old overlap,
    # establish the sparse coordinate characterization used below.
    characterization_cells = 0
    for vector in range(1, 11):
        for spin in range(32):
            y = gamma_traceless_spatial(vector, spin)
            w = wedge_gamma(y)
            for axis in range(1, 11):
                for source_spin, value in enumerate(
                        y[32 * axis:32 * axis + 32]):
                    target, sign = gate.G[0][source_spin]
                    assert 9 * w.get((0, axis, target), 0) == (
                        8 * sign * value)
                    characterization_cells += 1
            raw = defaultdict(int)
            for a, b in itertools.combinations(range(1, 11), 2):
                for source_spin, value in enumerate(
                        y[32 * b:32 * b + 32]):
                    if value:
                        target, sign = gate.G[a][source_spin]
                        raw[a, b, target] += sign * value
                for source_spin, value in enumerate(
                        y[32 * a:32 * a + 32]):
                    if value:
                        target, sign = gate.G[b][source_spin]
                        raw[a, b, target] -= sign * value
            for key in set(raw) | {key for key in w if key[0] != 0}:
                assert 9 * w.get(key, 0) == raw.get(key, 0)
                characterization_cells += 1

    columns = basis_columns(span)

    @lru_cache(maxsize=10000)
    def raw_combo_all(name, index):
        orders = [order for source, copy, order, mode in columns
                  if source == name and copy == 0 and mode == 0]
        assert len(orders) == len(KERNEL[name])
        outputs = [defaultdict(int) for _ in range(32)]
        indices = gate.INDEX[name][index]
        orientations = (indices, indices[::-1]) if name == "hook1" and (
            indices[0] != indices[1]) else (indices,)
        for oriented in orientations:
            for a, b in PAIRS:
                factors = {"x": gate.G[a], "y": gate.G[b], "p": gate.G[0]}
                metric = gate.ETA[a] * gate.ETA[b]
                if name.startswith("form"):
                    factors["A"] = gate.word(gate.G, oriented)
                    for axis in oriented:
                        metric *= gate.ETA[axis]
                elif name == "hook1":
                    i, axis = oriented
                    factors["i"] = gate.G[i]
                    factors["A"] = gate.G[axis]
                    metric *= gate.ETA[i] * gate.ETA[axis]
                else:
                    i, exterior = oriented
                    factors["i"] = gate.G[i]
                    factors["A"] = gate.word(gate.G, exterior)
                    metric *= gate.ETA[i]
                    for axis in exterior:
                        metric *= gate.ETA[axis]
                for coefficient, order in zip(KERNEL[name], orders):
                    if not coefficient:
                        continue
                    swapped = tuple("y" if label == "x" else
                                    "x" if label == "y" else label
                                    for label in order)
                    for sequence, sign in ((order, 1), (swapped, -1)):
                        gamma = gate.IDENTITY
                        for label in sequence:
                            gamma = product(gamma, factors[label])
                        for charge, (spin, gamma_sign) in enumerate(gamma):
                            outputs[charge][a, b, spin] += (
                                coefficient * sign * metric * gamma_sign)
        return tuple({key: value for key, value in item.items() if value}
                     for item in outputs)

    results = {}
    first_failure = None
    for name in KERNEL:
        checked = 0
        max_raw_support = 0
        max_projected_support = 0
        for index in range(len(gate.INDEX[name])):
            terms = (hook_basis(int(name[-1]), *gate.INDEX[name][index])
                     if name in ("hook2", "hook3") else [(index, 1)])
            source_rows = [(weight, raw_combo_all(name, j))
                           for j, weight in terms]
            for charge in range(32):
                raw = defaultdict(int)
                for weight, images in source_rows:
                    for key, value in images[charge].items():
                        raw[key] += weight * value
                raw = {key: value for key, value in raw.items() if value}
                w = projector(raw)
                valid, defect = check_overlap(w)
                checked += 1
                max_raw_support = max(max_raw_support, len(raw))
                max_projected_support = max(max_projected_support, len(w))
                if not valid:
                    first_failure = [name, index, charge, defect]
                    break
            if first_failure:
                break
        results[name] = {
            "physical_generator_charge_rows_checked": checked,
            "max_raw_support": max_raw_support,
            "max_projected_support": max_projected_support,
            "source_kernel_coefficients": list(KERNEL[name]),
        }
        print(name, checked, first_failure, flush=True)
        if first_failure:
            break
    report = {
        "schema": "direct-p04-w1408-source-old-overlap-kernel-v1",
        "passed": first_failure is None,
        "old_overlap_characterization_cells_checked": characterization_cells,
        "physical_source_tests": results,
        "first_failure": first_failure,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, SCREEN, INTERSECTION,
                                      Path(__file__))},
        "scope": "At p=e0, tests the one-dimensional kernel of the six-row non-old functional in each complete W1408 degree-one source Hom block against the exact 288-dimensional old-overlap subspace on every projected physical auxiliary generator and source spinor charge. This excludes constant-source derivative returns and other arrows.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["passed"], first_failure)


if __name__ == "__main__":
    main()
