#!/usr/bin/env python3
"""Independent pinned-gamma reconstruction of two decisive reverse rows."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import permutation, product

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PRODUCER = BASE / "w320_mixed_joint_raw87_separator_v1.json"
OUT = BASE / "w320_mixed_joint_decisive_rows_independent_v1.json"
GAMMA_BINDING = ROOT / "results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
DEN = 38720


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    assert producer["passed"]
    binding = json.loads(GAMMA_BINDING.read_text())
    gamma_path = ROOT / binding["gamma_source"]
    assert sha(gamma_path) == binding["gamma_source_sha256"]
    payload = gamma_path.read_bytes()
    offset = 8 + 2 * 1024 * 8
    gamma = [permutation(payload[offset + 1024 * i:offset + 1024 * (i + 1)])
             for i in range(11)]
    charge_matrix = permutation(payload[offset + 11 * 1024:offset + 12 * 1024])
    identity = [(i, 1) for i in range(32)]
    eta = [-1] + [1] * 10

    def matrix(axes, charged=False):
        result = charge_matrix if charged else identity
        for axis in axes:
            result = product(result, gamma[axis])
        return result

    def projected(raw):
        trace = [0] * 32
        for u in range(11):
            for spin in range(32):
                value = raw[32 * u + spin]
                if value:
                    output, sign = gamma[u][spin]
                    trace[output] += sign * value
        result = [11 * value for value in raw]
        for u in range(11):
            for spin, value in enumerate(trace):
                if value:
                    output, sign = gamma[u][spin]
                    result[32 * u + output] -= eta[u] * sign * value
        return result

    target = (3, 4, 5)
    return_charge = 0
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    bf_offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw,
              bf_offset + 4 * ((return_charge * 231 + 175) * 352 + index))[0]
              for index in range(352)]
    expected_bf = [0] * 352
    for position, u in enumerate(target):
        action = matrix(tuple(axis for axis in target if axis != u), charged=True)
        for spin, (output, sign) in enumerate(action):
            if output == return_charge:
                expected_bf[32 * u + spin] -= (-1 if position % 2 else 1) * eta[u] * sign
    assert bf == expected_bf
    bf_nonzero = [(index, value) for index, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3

    def return_pair(w):
        interior = 0
        for position, u in enumerate(target):
            action = matrix(tuple(axis for axis in target if axis != u) + (0,),
                            charged=True)
            for spin in range(32):
                value = w[32 * u + spin]
                if value and action[spin][0] == return_charge:
                    interior += (-1 if position % 2 else 1) * eta[u] * value * action[spin][1]
        action = matrix(target, charged=True)
        contraction = sum(w[spin] * action[spin][1]
                          for spin in range(32) if action[spin][0] == return_charge)
        return [interior, contraction]

    solution = json.loads(SOLUTION.read_text())
    old_coefficients = {
        item["irrep"]: [[int(Fraction(value) * DEN) for value in values]
                         for values in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    checks = []
    for name, charge, source_axes, source_start, constant_start in (
        ("form2", 14, (0, 1), 13, 73),
        ("hook1", 14, (0, 1), 37, 81),
    ):
        row = [0] * 88
        old = 0
        orders = ([tuple(order) for order in __import__("itertools").permutations("Apu")]
                  if name == "form2" else
                  [tuple(order) for order in __import__("itertools").permutations("abpu")])
        for q, order in enumerate(orders):
            raw = [0] * 352
            for u in range(11):
                orientations = (source_axes,) if name == "form2" else (
                    source_axes, source_axes[::-1])
                for orientation in orientations:
                    if name == "form2":
                        factors = {"A": matrix(source_axes), "p": gamma[0], "u": gamma[u]}
                    else:
                        factors = {"a": gamma[orientation[0]], "b": gamma[orientation[1]],
                                   "p": gamma[0], "u": gamma[u]}
                    action = identity
                    for factor in order:
                        action = product(action, factors[factor])
                    spin, sign = action[charge]
                    metric = eta[u] * eta[source_axes[0]] * eta[source_axes[1]]
                    raw[32 * u + spin] += metric * sign
            projected_raw = projected(raw)
            row[source_start + q] = sum(value * projected_raw[index]
                                        for index, value in bf_nonzero)
            old += old_coefficients[name][0][q] * sum(
                value * raw[index] for index, value in bf_nonzero)
        raw_constant = [0] * 352
        if name == "form2":
            metric = eta[source_axes[0]] * eta[source_axes[1]]
            for position, u in enumerate(source_axes):
                remainder = tuple(axis for axis in source_axes if axis != u)
                spin, sign = matrix(remainder)[charge]
                raw_constant[32 * u + spin] += metric * (
                    -1 if position % 2 else 1) * sign
        else:
            a, b = source_axes
            metric = eta[a] * eta[b]
            for u in range(11):
                if a == u:
                    spin, sign = gamma[b][charge]
                    raw_constant[32 * u + spin] += 22 * metric * sign
                if b == u:
                    spin, sign = gamma[a][charge]
                    raw_constant[32 * u + spin] += 22 * metric * sign
        row[constant_start:constant_start + 2] = return_pair(projected(raw_constant))
        row[-1] = -old
        descriptor = ("reverse:form2:0:0:14" if name == "form2"
                      else "reverse:hook1:0:1:14")
        expected = producer["separator_input_rows"][descriptor]
        assert row == expected, (descriptor, [(i, a, b) for i, (a, b)
                                              in enumerate(zip(row, expected)) if a != b][:8])
        checks.append({"descriptor": descriptor, "row_sha256": hashlib.sha256(
            json.dumps(row, separators=(",", ":")).encode()).hexdigest(),
            "nonzero_source_cells": sum(value != 0 for value in row[:87]),
            "rhs": row[87]})
    result = {
        "schema": "direct-p04-w320-mixed-joint-decisive-rows-independent-v1",
        "passed": True,
        "archived_bf_cells_reconstructed": 352,
        "decisive_reverse_rows_reconstructed": checks,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, GAMMA_BINDING, gamma_path,
                                      SOLUTION, LAYOUT, old_source, Path(__file__))},
        "scope": "Independent pinned-gamma and archived BF-byte reconstruction of the form2 and hook1 reverse rows in the exact separator. Other selected gauge rows are checked by the producer and rowspace auditor, not independently physically rebuilt here.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checks)


if __name__ == "__main__":
    main()
