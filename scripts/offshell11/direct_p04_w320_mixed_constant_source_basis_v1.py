#!/usr/bin/env python3
"""Typed constant auxiliary-to-W320 source maps for the mixed-degree test."""

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

from direct_splitting_p04_w320_projected_gauge_rank_search import projected
from p04_aux330_variance_canary import spin_action, vector_action
from p04_aux_hook_variance_canary import form_action as hook_form_action
import p04_aux_hook_projector as hook
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
OUT = BASE / "w320_mixed_constant_source_basis_v1.json"
INVENTORY = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/new_fermion_rep_independent_audit.json"

LABELS = [(name, copy) for name in ("form1", "form2", "form3")
          for copy in (0, 1)] + [(name, 0) for name in ("hook1", "hook2", "hook3")]
CHARGE_INVERSE = {beta: (spin, sign)
                  for spin, (beta, sign) in enumerate(gate.C)}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def raw_constant_source(name, index, charge):
    out = [0] * 352
    if name.startswith("form"):
        triple = gate.INDEX[name][index]
        metric = 1
        for axis in triple:
            metric *= gate.ETA[axis]
        for position, u in enumerate(triple):
            remainder = tuple(axis for axis in triple if axis != u)
            spin, sign = gate.word(gate.G, remainder)[charge]
            out[32 * u + spin] += metric * (-1 if position % 2 else 1) * sign
    elif name == "hook1":
        a, b = gate.INDEX[name][index]
        metric = gate.ETA[a] * gate.ETA[b]
        scale = 2 if a != b else 1
        for u in range(11):
            if a == u:
                spin, sign = gate.G[b][charge]
                out[32 * u + spin] += scale * metric * 11 * sign
            if b == u:
                spin, sign = gate.G[a][charge]
                out[32 * u + spin] += scale * metric * 11 * sign
            if a == b:
                spin, sign = gate.G[u][charge]
                out[32 * u + spin] -= scale * metric * 2 * gate.ETA[a] * gate.ETA[u] * sign
    else:
        assert name in ("hook2", "hook3")
        k = int(name[-1])
        i, exterior = gate.INDEX[name][index]
        metric = gate.ETA[i]
        for axis in exterior:
            metric *= gate.ETA[axis]
        for u in range(11):
            for beta, value in hook.hook(k, i, exterior, u, charge).items():
                spin, sign = CHARGE_INVERSE[beta]
                out[32 * u + spin] += metric * gate.ETA[u] * sign * value
    return out


def constant_source(name, index, charge):
    return projected(raw_constant_source(name, index, charge))


def exterior_action(a, b, exterior):
    out = {}
    for position, axis in enumerate(exterior):
        for target, coefficient in vector_action(a, b, axis, True):
            axes = list(exterior)
            axes[position] = target
            if len(set(axes)) < len(axes):
                continue
            inversions = sum(axes[i] > axes[j]
                             for i in range(len(axes)) for j in range(i + 1, len(axes)))
            final = tuple(sorted(axes))
            out[final] = out.get(final, 0) + coefficient * (-1 if inversions % 2 else 1)
    return {key: value for key, value in out.items() if value}


def input_action(name, index, a, b):
    if name.startswith("form"):
        exterior = gate.INDEX[name][index]
        return [(gate.INDEX[name].index(final), coefficient)
                for final, coefficient in exterior_action(a, b, exterior).items()]
    if name == "hook1":
        pair = gate.INDEX[name][index]
        n_input = 1 if pair[0] == pair[1] else 2
        out = {}
        for position in (0, 1):
            for target, coefficient in vector_action(a, b, pair[position], True):
                final = list(pair)
                final[position] = target
                final = tuple(sorted(final))
                n_output = 1 if final[0] == final[1] else 2
                out[final] = out.get(final, Fraction(0)) + Fraction(
                    n_input * coefficient, n_output)
        return [(gate.INDEX[name].index(final), coefficient)
                for final, coefficient in out.items() if coefficient]
    i, exterior = gate.INDEX[name][index]
    out = {}
    for target, coefficient in vector_action(a, b, i, True):
        out[(target, exterior)] = out.get((target, exterior), 0) + coefficient
    for final, coefficient in hook_form_action(a, b, exterior, True).items():
        out[(i, final)] = out.get((i, final), 0) + coefficient
    return [(gate.INDEX[name].index(final), coefficient)
            for final, coefficient in out.items() if coefficient]


def check_covariance(name, index, charge, a, b):
    source = raw_constant_source(name, index, charge)
    lhs = [0] * 352
    for u in range(11):
        for spin in range(32):
            value = source[32 * u + spin]
            if not value:
                continue
            for target, factor in vector_action(a, b, u, False):
                lhs[32 * target + spin] += factor * value
            target, factor = spin_action(gate.G, a, b, spin)
            lhs[32 * u + target] += factor * value
    target, factor = spin_action(gate.G, a, b, charge)
    rhs = [factor * value for value in raw_constant_source(name, index, target)]
    for next_index, coefficient in input_action(name, index, a, b):
        next_source = raw_constant_source(name, next_index, charge)
        rhs = [value + coefficient * next_value
               for value, next_value in zip(rhs, next_source)]
    assert lhs == rhs, (name, index, charge, a, b)


def main():
    assert not OUT.exists()
    assert hook.G == gate.G and hook.C == gate.C
    inventory = json.loads(INVENTORY.read_text())
    assert inventory["passed"] and len(LABELS) == 9
    for name, _ in LABELS:
        target = {"form1": "form11", "form2": "form55", "form3": "form165"}.get(name, name)
        assert inventory["Hom_rows"][target]["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    indices = {}
    checks = 0
    for name in dict.fromkeys(name for name, _ in LABELS):
        size = len(gate.INDEX[name])
        samples = (0, size // 2)
        indices[name] = list(samples)
        for a, b in itertools.combinations(range(11), 2):
            for index in samples:
                for charge in (0, 7):
                    check_covariance(name, index, charge, a, b)
                    checks += 1
    assert checks == 6 * 55 * 2 * 2 == 1320
    nonzero_examples = []
    for name, copy in LABELS:
        witness = next((index for index in range(len(gate.INDEX[name]))
                        if any(constant_source(name, index, 0))), None)
        assert witness is not None
        nonzero_examples.append({"name": name, "copy": copy,
                                 "basis_index": witness,
                                 "projected_nonzero_cells": sum(
                                     bool(value) for value in constant_source(name, witness, 0))})
    result = {
        "schema": "direct-p04-w320-mixed-constant-source-basis-v1",
        "passed": True,
        "constant_source_labels": [list(item) for item in LABELS],
        "constant_source_dimension": len(LABELS),
        "per_irrep_Hom_dimension": 1,
        "source_covariance_checks": checks,
        "covariance_sample_indices": indices,
        "nonzero_projected_examples": nonzero_examples,
        "spatially_active_linear_return_dimension": 2,
        "linear_outer_envelope_columns": 69 + 2 * len(LABELS),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (INVENTORY, Path(gate.__file__),
                                      Path(hook.__file__), Path(__file__))},
        "scope": "Nine explicit constant auxiliary-to-W320 source maps, one per auxiliary copy/type, with sampled exact Lorentz covariance and nonzero P320 image. Together with two spatial return maps these supply the 18 new columns of the 87-column mixed-degree linear outer envelope. No joint gauge/reverse equation is solved.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checks, result["linear_outer_envelope_columns"])


if __name__ == "__main__":
    main()
