#!/usr/bin/env python3
"""Independent pinned-gamma replay of the first-derivative W320 separator."""

import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import permutation, product

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PRODUCER = BASE / "w320_a3_derivative_return_separator_v1.json"
OUT = BASE / "w320_a3_derivative_return_separator_independent_v1.json"
GAMMA_BINDING = ROOT / "results/direct_splitting_p04_repeated_form_projector_20261101/receipt.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"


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
    eta = [-1] + [1] * 10
    identity = [(i, 1) for i in range(32)]

    def matrix(axes, charged=False):
        result = charge_matrix if charged else identity
        for axis in axes:
            result = product(result, gamma[axis])
        return result

    target = (3, 4, 5)
    charge = 0
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    boson = 66 + list(itertools.combinations(range(11), 3)).index(target)
    assert boson == 175
    bf_offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw,
               bf_offset + 4 * ((charge * 231 + boson) * 352 + index))[0]
              for index in range(352)]
    expected_bf = [0] * 352
    for position, u in enumerate(target):
        action = matrix(tuple(axis for axis in target if axis != u), charged=True)
        for spin, (output, sign) in enumerate(action):
            if output == charge:
                expected_bf[32 * u + spin] -= (-1 if position % 2 else 1) * eta[u] * sign
    assert bf == expected_bf
    solution = json.loads(SOLUTION.read_text())
    form3 = next(item for item in solution["per_irrep"] if item["irrep"] == "form3")
    coefficients = [Fraction(value) for value in form3["coefficient_matrix"][0]]
    rows = []
    for triple in ((0, 1, 2), (3, 4, 5), (3, 6, 7)):
        metric = eta[triple[0]] * eta[triple[1]] * eta[triple[2]]
        source = [0] * 352
        for position, u in enumerate(triple):
            action = matrix(tuple(axis for axis in triple if axis != u))
            spin, sign = action[charge]
            source[32 * u + spin] += metric * (-1 if position % 2 else 1) * sign
        trace = [0] * 32
        for u in range(11):
            for spin in range(32):
                value = source[32 * u + spin]
                if value:
                    output, sign = gamma[u][spin]
                    trace[output] += sign * value
        projected = [11 * value for value in source]
        for u in range(11):
            for spin, value in enumerate(trace):
                if value:
                    output, sign = gamma[u][spin]
                    projected[32 * u + output] -= eta[u] * sign * value
        interior = 0
        for position, u in enumerate(target):
            action = matrix(tuple(axis for axis in target if axis != u) + (0,), charged=True)
            for spin in range(32):
                value = projected[32 * u + spin]
                if value and action[spin][0] == charge:
                    interior += (-1 if position % 2 else 1) * eta[u] * value * action[spin][1]
        action = matrix(target, charged=True)
        contraction = sum(projected[spin] * action[spin][1]
                          for spin in range(32) if action[spin][0] == charge)
        orders = []
        for order in itertools.permutations("Apu"):
            total = 0
            for u in range(11):
                factors = {"A": matrix(triple), "p": gamma[0], "u": gamma[u]}
                act = identity
                for symbol in order:
                    act = product(act, factors[symbol])
                spin, sign = act[charge]
                total += metric * eta[u] * sign * bf[32 * u + spin]
            orders.append(total)
        old = sum(value * coefficient for value, coefficient in zip(orders, coefficients))
        rows.append({"auxiliary_input_triple": list(triple),
                     "eleven_times_return_basis": [interior, contraction],
                     "old_BF_Y": str(old),
                     "source_support": [[i, v] for i, v in enumerate(source) if v],
                     "old_order_responses": orders})
    assert [item["eleven_times_return_basis"] for item in rows] == [
        [-9, 8], [-24, 3], [-2, 3]]
    assert [item["old_BF_Y"] for item in rows] == ["-9/2", "-54", "0"]
    for actual, expected in zip(rows, producer["rows"]):
        assert actual["auxiliary_input_triple"] == expected["auxiliary_input_triple"]
        assert actual["eleven_times_return_basis"] == expected["eleven_times_return_basis"]
        assert actual["old_BF_Y"] == expected["old_BF_Y"]
        assert actual["source_support"] == expected["constant_source_nonzero"]
    dual = [-6, 1, 15]
    assert [sum(dual[i] * rows[i]["eleven_times_return_basis"][j]
                for i in range(3)) for j in range(2)] == [0, 0]
    assert sum(dual[i] * Fraction(rows[i]["old_BF_Y"])
               for i in range(3)) == -27
    result = {
        "schema": "direct-p04-w320-a3-derivative-return-separator-independent-v1",
        "passed": True,
        "bf_row_cells_checked": 352,
        "rows": rows,
        "separator": dual,
        "separator_on_return_columns": [0, 0],
        "separator_on_old_reverse_cross": "-27",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRODUCER, GAMMA_BINDING, gamma_path, SOLUTION,
                                      LAYOUT, old_source, Path(__file__))},
        "scope": "Independent direct permutation-gamma, gamma-trace projector and archived BF byte replay of the exact three-row obstruction. Does not independently prove the global Hom dimensions or full closure.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), -27)


if __name__ == "__main__":
    main()
