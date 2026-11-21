#!/usr/bin/env python3
"""Independent form3 holdout and rational rowspace audit of the final separator."""

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import permutation, product
from direct_p04_w1408_form3copy1_eight_dual_v1 import raw_clifford
from direct_p04_w1408_hook3_eight_row_independent_v1 import exact_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PRODUCER = BASE / "w1408_two_channel_eight_row_obstruction_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
GAMMA_BINDING = ROOT / "results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w1408_two_channel_eight_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    solution = json.loads(SOLUTION.read_text())
    binding = json.loads(GAMMA_BINDING.read_text())
    assert producer["passed"] and solution["passed"]
    gamma_path = ROOT / binding["gamma_source"]
    assert sha(gamma_path) == binding["gamma_source_sha256"]
    payload = gamma_path.read_bytes()
    offset = 8 + 2 * 1024 * 8
    gamma = [permutation(payload[offset + 1024 * index:offset + 1024 * (index + 1)])
             for index in range(11)]
    charge_matrix = permutation(payload[offset + 11 * 1024:offset + 12 * 1024])
    identity = [(index, 1) for index in range(32)]
    eta = [-1] + [1] * 10

    def matrix(axes, charged=False):
        result = charge_matrix if charged else identity
        for axis in axes:
            result = product(result, gamma[axis])
        return result

    def project(raw):
        trace = [0] * 32
        for u in range(11):
            for spin in range(32):
                value = raw[32 * u + spin]
                if value:
                    target, sign = gamma[u][spin]
                    trace[target] += sign * value
        image = [11 * value for value in raw]
        for u in range(11):
            for spin, value in enumerate(trace):
                if value:
                    target, sign = gamma[u][spin]
                    image[32 * u + target] -= eta[u] * sign * value
        return image

    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    archived = ROOT / layout["path"]
    assert sha(archived) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"]
                  if item["name"] == "BF")
    with archived.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from(
            "<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + index))[0]
            for index in range(352)]
    bf_nonzero = [(index, value) for index, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3
    exterior = (1, 3, 4)
    source_charge = 24
    coefficients = next(item for item in solution["per_irrep"]
                        if item["irrep"] == "form3")
    scales = [int(Fraction(value) * 38720)
              for value in coefficients["coefficient_matrix"][1]]
    row = [Fraction(0)] * 90
    old = 0
    for q, order in enumerate(itertools.permutations("Apu")):
        raw = [0] * 352
        for u in range(11):
            factors = {"A": matrix(exterior), "p": gamma[0], "u": gamma[u]}
            action = identity
            for label in order:
                action = product(action, factors[label])
            spin, sign = action[source_charge]
            raw[32 * u + spin] += eta[u] * sign
        image = project(raw)
        row[31 + q] = sum(value * image[index]
                          for index, value in bf_nonzero)
        old += scales[q] * sum(value * raw[index]
                               for index, value in bf_nonzero)
    raw_constant = [0] * 352
    for position, u in enumerate(exterior):
        remaining = tuple(axis for axis in exterior if axis != u)
        spin, sign = matrix(remaining)[source_charge]
        raw_constant[32 * u + spin] += ((-1) ** position) * sign
    projected = project(raw_constant)
    target = (3, 4, 5)
    interior = 0
    for position, u in enumerate(target):
        action = matrix(tuple(axis for axis in target if axis != u) + (0,),
                        charged=True)
        for spin in range(32):
            if projected[32 * u + spin] and action[spin][0] == 0:
                interior += ((-1) ** position) * eta[u] * (
                    projected[32 * u + spin] * action[spin][1])
    action = matrix(target, charged=True)
    contraction = sum(projected[spin] * action[spin][1]
                      for spin in range(32) if action[spin][0] == 0)
    row[79:81] = [interior, contraction]
    row[88] = Fraction(raw_clifford(53, source_charge, 0), 8)
    row[89] = -old
    expected = [Fraction(value) for value in producer["separator_input_rows"][
        "holdout:form3:1:53:24"]]
    assert row == expected and row[88] == Fraction(-1, 15) and row[89] == 0
    rows = [[Fraction(value) for value in producer["separator_input_rows"][key]]
            for key, _ in producer["separator"]]
    weights = [Fraction(value) for _, value in producer["separator"]]
    assert exact_rank([line[:89] for line in rows]) == 7
    assert exact_rank(rows) == 8
    combined = [sum(weight * line[column]
                    for weight, line in zip(weights, rows)) for column in range(90)]
    assert combined[:89] == [0] * 89 and combined[89] == -457380
    mutated = [line[:] for line in rows]
    mutated[0][31] += 1
    assert sum(weight * line[31] for weight, line in zip(weights, mutated)) == 1
    report = {
        "schema": "direct-p04-w1408-two-channel-eight-independent-v1",
        "passed": True,
        "form3_copy1_holdout_full90_cells_reconstructed": True,
        "form3_copy1_W1408_curvature_adjoint_cell": str(row[88]),
        "exact_source_and_augmented_ranks": [7, 8],
        "exact_dual_rhs": str(combined[89]),
        "mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, SOLUTION, GAMMA_BINDING,
                                      gamma_path, LAYOUT, archived,
                                      Path(__file__))},
        "scope": "Independent pinned-gamma/archived-BF replay of the form3-copy1 reverse holdout, raw-Clifford adjoint replay of its W1408 curvature cell, and separate exact rowspace arithmetic. Other rows inherit prior checks.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), combined[89])


if __name__ == "__main__":
    main()
