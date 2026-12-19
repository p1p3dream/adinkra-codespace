#!/usr/bin/env python3
"""Independent sparse-input reconstruction of the S32 separator evaluation."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as old

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SEPARATOR = BASE / "w320_mixed_joint_raw87_separator_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
PRODUCER = BASE / "s32_extension_separator_v1.json"
OUT = BASE / "s32_extension_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def apply(axes, charge):
    spin, sign = charge, 1
    for axis in reversed(axes):
        spin, factor = old.G[axis][spin]
        sign *= factor
    return spin, sign


def return_value(spin, charge, linear):
    axes = (0, 3, 4, 5) if linear else (3, 4, 5)
    out, sign = apply(axes, spin)
    out, factor = old.C[out]
    return sign * factor if out == charge else 0


def source_value(name, index, charge, order, target):
    if name == "form0":
        factor_axes = {"p": (0,)}
        metric = 1
    elif name.startswith("form"):
        axes = old.INDEX[name][index]
        factor_axes = {"A": axes, "p": (0,)}
        metric = 1
        for axis in axes:
            metric *= old.ETA[axis]
    elif name == "hook1":
        a, b = old.INDEX[name][index]
        factor_axes = {"a": (a,), "b": (b,), "p": (0,)}
        metric = old.ETA[a] * old.ETA[b]
    else:
        i, axes = old.INDEX[name][index]
        factor_axes = {"i": (i,), "A": axes, "p": (0,)}
        metric = old.ETA[i]
        for axis in axes:
            metric *= old.ETA[axis]
    axes = tuple(axis for label in order for axis in factor_axes[label])
    spin, sign = apply(axes, charge)
    return metric * sign if spin == target else 0


def sparse_input(name, copy, dual, preflight):
    coefficients = defaultdict(Fraction)
    for key, weight in dual:
        if key.startswith("reverse:"):
            _, row_name, row_copy, index, charge = key.split(":")
            if row_name == name and int(row_copy) == copy:
                coefficients[(int(index), int(charge), 0)] += weight
            continue
        row = preflight["pivot_rows"][int(key.split(":")[1])]
        if row["kind"] == "reverse":
            if name == "form3" and row["copy"] == copy:
                index = old.INDEX[name].index(tuple(row["auxiliary_input_triple"]))
                coefficients[(index, row["source_charge"],
                              row["return_charge"])] += weight
        elif name != "form0":
            for source_copy, index, value in old.sources(
                    name, row["old_gauge_spinor"], row["old_auxiliary_charge"]):
                if source_copy == copy:
                    coefficients[(index, row["source_charge"], 0)] += weight * value
    return {key: value for key, value in coefficients.items() if value}


def evaluate(name, copy, order, linear, sparse):
    total = Fraction(0)
    for (index, source_charge, return_charge), coefficient in sparse.items():
        for spin in range(32):
            source = source_value(name, index, source_charge, order, spin)
            if source:
                total += coefficient * source * return_value(spin,
                                                               return_charge, linear)
    return total


def main():
    assert not OUT.exists()
    separator = json.loads(SEPARATOR.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    producer = json.loads(PRODUCER.read_text())
    assert separator["passed"] and preflight["passed"] and producer["passed"]
    dual = [(key, Fraction(value)) for key, value in separator["exact_separator"]]
    sparse = {}
    for item in producer["raw_column_results"]:
        name, copy = item["source"], item["copy"]
        key = (name, copy)
        if key not in sparse:
            sparse[key] = sparse_input(name, copy, dual, preflight)
        linear = item["degree"] == "source0_return1"
        value = evaluate(name, copy, tuple(item["order"]), linear, sparse[key])
        assert value == Fraction(item["dual"]) == 0, (item, value)
    assert len(producer["raw_column_results"]) == 37
    assert not sparse[("form0", 0)]
    # A one-unit perturbation of the hook1 reverse input must be visible.
    modified = dict(sparse[("hook1", 0)])
    modified[(1, 14, 0)] = modified.get((1, 14, 0), 0) + 1
    mutation = evaluate("hook1", 0, ("a", "b", "p"), False, modified)
    assert mutation != 0
    report = {
        "schema": "direct-p04-s32-extension-independent-v1",
        "passed": True,
        "s32_raw_columns_replayed": 37,
        "scalar_constant_column_zero": True,
        "all_duals_zero": True,
        "sparse_input_term_counts": {f"{name}:{copy}": len(terms)
                                      for (name, copy), terms in sparse.items()},
        "hook1_reverse_input_mutation_response": str(mutation),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SEPARATOR, PREFLIGHT, PRODUCER,
                                      Path(old.__file__), Path(__file__))},
        "scope": "Separate sparse-input aggregation and direct gamma permutation replay of all 37 nontrivial raw S32 columns. It shares the archived gauge-source table and pinned gamma data but not the producer source or dual-evaluation code.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), mutation)


if __name__ == "__main__":
    main()
