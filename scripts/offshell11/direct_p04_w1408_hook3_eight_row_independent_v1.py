#!/usr/bin/env python3
"""Independent holdout-row and exact arithmetic audit of the eight-row gate."""

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import permutation, product
from direct_p04_w1408_hook3_separator_independent_v1 import response as adjoint_response
import p04_aux_mixed_y_gauge_gate as old_gauge

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PRODUCER = BASE / "w1408_hook3_eight_row_obstruction_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
GAMMA_BINDING = ROOT / "results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w1408_hook3_eight_row_independent_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def exact_rank(rows):
    basis = {}
    for original in rows:
        work = [Fraction(value) for value in original]
        for pivot in sorted(basis):
            if work[pivot]:
                factor = work[pivot]
                work = [value - factor * saved
                        for value, saved in zip(work, basis[pivot])]
        pivot = next((index for index, value in enumerate(work) if value), None)
        if pivot is not None:
            basis[pivot] = [value / work[pivot] for value in work]
    return len(basis)


def main():
    assert not OUT.exists()
    producer = json.loads(PRODUCER.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(SOLUTION.read_text())
    binding = json.loads(GAMMA_BINDING.read_text())
    assert producer["passed"] and preflight["passed"] and solution["passed"]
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
                if raw[32 * u + spin]:
                    target, sign = gamma[u][spin]
                    trace[target] += sign * raw[32 * u + spin]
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
    coefficients = next(item for item in solution["per_irrep"]
                        if item["irrep"] == "form1")
    scales = [int(Fraction(value) * 38720)
              for value in coefficients["coefficient_matrix"][0]]
    row = [0] * 89
    old = 0
    for q, order in enumerate(itertools.permutations("Apu")):
        raw = [0] * 352
        for u in range(11):
            factors = {"A": gamma[0], "p": gamma[0], "u": gamma[u]}
            action = identity
            for label in order:
                action = product(action, factors[label])
            spin, sign = action[31]
            raw[32 * u + spin] += eta[0] * eta[u] * sign
        image = project(raw)
        row[1 + q] = sum(value * image[index]
                         for index, value in bf_nonzero)
        old += scales[q] * sum(value * raw[index]
                               for index, value in bf_nonzero)
    raw_constant = [0] * 352
    raw_constant[31] = eta[0]
    projected = project(raw_constant)
    triple = (3, 4, 5)
    interior = 0
    for position, u in enumerate(triple):
        action = matrix(tuple(axis for axis in triple if axis != u) + (0,),
                        charged=True)
        for spin in range(32):
            if projected[32 * u + spin] and action[spin][0] == 0:
                interior += ((-1) ** position) * eta[u] * (
                    projected[32 * u + spin] * action[spin][1])
    action = matrix(triple, charged=True)
    contraction = sum(projected[spin] * action[spin][1]
                      for spin in range(32) if action[spin][0] == 0)
    row[69:71] = [interior, contraction]
    row[88] = -old
    expected = [Fraction(value) for value in producer["separator_input_rows"][
        "holdout:form1:0:0:31"]]
    assert row == expected and row[88] == 0
    seed = preflight["pivot_rows"][18]
    assert seed["kind"] == "gauge"
    seed18_new = sum(coefficient * adjoint_response(index, seed["source_charge"])
                     for _, index, coefficient in old_gauge.sources(
                         "hook3", seed["old_gauge_spinor"],
                         seed["old_auxiliary_charge"]))
    assert seed18_new == Fraction(-512, 5)
    assert seed18_new == Fraction(producer["separator_input_rows"]["seed:18"][87])
    rows = [[Fraction(value) for value in producer["separator_input_rows"][key]]
            for key, _ in producer["separator"]]
    weights = [Fraction(value) for _, value in producer["separator"]]
    assert exact_rank([row[:88] for row in rows]) == 7
    assert exact_rank(rows) == 8
    combined = [sum(weight * row[column]
                    for weight, row in zip(weights, rows)) for column in range(89)]
    assert combined[:88] == [0] * 88 and combined[88] == 1372140
    mutated = [row[:] for row in rows]
    mutated[0][1] += 1
    assert sum(weight * row[1] for weight, row in zip(weights, mutated)) == 1
    report = {
        "schema": "direct-p04-w1408-hook3-eight-row-independent-v1",
        "passed": True,
        "holdout_form1_reverse_row_full89_reconstructed": True,
        "holdout_form1_reverse_rhs": row[88],
        "seed18_W1408_column_adjoint_replay": str(seed18_new),
        "exact_source_and_augmented_ranks": [7, 8],
        "exact_dual_rhs": str(combined[88]),
        "mutation_detected": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, PREFLIGHT, SOLUTION,
                                      GAMMA_BINDING, gamma_path, LAYOUT,
                                      archived, Path(__file__))},
        "scope": "Independent pinned-gamma/archived-BF replay of the new form1 holdout row, projected-unit adjoint replay of the new seed18 W1408 cell, and separate exact eight-row arithmetic. Other six rows inherit their earlier archived physical-row checks.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), combined[88])


if __name__ == "__main__":
    main()
