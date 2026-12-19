#!/usr/bin/env python3
"""Independent adjoint-return replay of the W1408 hook3 separator column."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w1408_a3_return_inventory_v1 import returns
from p04_new_fermion1408_hook429_probe_v2 import ETA, G, projector
import p04_aux_mixed_y_gauge_gate as old

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SEPARATOR = BASE / "w320_mixed_joint_raw87_separator_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
PRODUCER = BASE / "w1408_hook3_separator_escape_v1.json"
OUT = BASE / "w1408_hook3_separator_independent_v1.json"
ORDER = ("i", "p", "A", "x", "y")
SWAP = ("i", "p", "A", "y", "x")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@lru_cache(maxsize=None)
def adjoint(a, b, spin):
    return returns(projector({(a, b, spin): 1}), 0)[0]


def raw_source_cell(index, charge, a, b, order):
    i, exterior = old.INDEX["hook3"][index]
    factors = {"i": G[i], "p": G[0], "A": old.word(G, exterior),
               "x": G[a], "y": G[b]}
    action = old.IDENTITY
    for name in order:
        action = product(action, factors[name])
    spin, sign = action[charge]
    metric = ETA[i] * ETA[a] * ETA[b]
    for axis in exterior:
        metric *= ETA[axis]
    return spin, metric * sign


def response(index, charge):
    result = Fraction(0)
    for a, b in itertools.combinations(range(11), 2):
        spin, coefficient = raw_source_cell(index, charge, a, b, ORDER)
        result += coefficient * adjoint(a, b, spin)
        spin, coefficient = raw_source_cell(index, charge, a, b, SWAP)
        result -= coefficient * adjoint(a, b, spin)
    return result


def main():
    assert not OUT.exists()
    separator = json.loads(SEPARATOR.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    producer = json.loads(PRODUCER.read_text())
    assert separator["passed"] and preflight["passed"] and producer["passed"]
    rows = []
    dual = Fraction(0)
    for key, weight_text in separator["exact_separator"]:
        value = Fraction(0)
        if key.startswith("seed:"):
            seed = preflight["pivot_rows"][int(key.split(":")[1])]
            if seed["kind"] == "gauge":
                coefficients = defaultdict(int)
                for _, index, factor in old.sources(
                        "hook3", seed["old_gauge_spinor"],
                        seed["old_auxiliary_charge"]):
                    coefficients[index] += factor
                value = sum(factor * response(index, seed["source_charge"])
                            for index, factor in coefficients.items() if factor)
        expected = next(item for item in producer["selected_row_values"]
                        if item["key"] == key)
        assert value == Fraction(expected["column_value"]), (key, value)
        dual += Fraction(weight_text) * value
        rows.append([key, str(value)])
    assert dual == Fraction(1296, 11)
    assert adjoint.cache_info().currsize <= 1760
    report = {
        "schema": "direct-p04-w1408-hook3-separator-independent-v1",
        "passed": True,
        "selected_rows_replayed": len(rows),
        "dual_on_new_column": str(dual),
        "row_values": rows,
        "adjoint_projected_unit_cells": adjoint.cache_info().currsize,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SEPARATOR, PREFLIGHT, PRODUCER,
                                      Path(old.__file__), Path(__file__))},
        "scope": "Separate projected-unit adjoint-return replay of the 12-row hook3 column. It shares pinned gamma and hook gauge-source data, but not the producer projected-source or return-evaluation path.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), dual)


if __name__ == "__main__":
    main()
