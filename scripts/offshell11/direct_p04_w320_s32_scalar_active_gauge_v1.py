#!/usr/bin/env python3
"""Replay the missing scalar-active gauge seeds with the all11 scalar old path."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w320_s32_corrected_reverse_scan_v2 import s32_columns
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, raw_source, source_labels,
)
import direct_p04_s32_extension_separator_v1 as s32
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SURVIVOR = BASE / "w320_s32_no_derivative_return_survivor_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
OLD_GAUGE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_full_e0.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_s32_scalar_active_gauge_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    survivor = json.loads(SURVIVOR.read_text())
    solution = json.loads(SOLUTION.read_text())
    old_gauge = json.loads(OLD_GAUGE.read_text())
    assert all(item["passed"] for item in (survivor, solution, old_gauge))
    coefficients = {int(i): Fraction(value) for i, value in
                    survivor["coefficient_vector"]}
    assert all(i < 69 or i >= 87 for i in coefficients)
    labels = source_labels()
    s32_labels = s32_columns()
    old_coefficients = {
        item["irrep"]: [[int(Fraction(value) * gate.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    names = ("form1", "form2", "form3", "hook1", "hook2", "hook3")
    gate.COEFF = {name: old_coefficients[name] for name in names}
    scalar = old_coefficients["form0"][1][0]
    assert scalar == old_gauge["scalar_return_integer_numerator"] == -237600
    C0 = product(gate.C, gate.G[0])
    scalar_actions = [product(gate.G[0], gate.G[u]) for u in range(11)]
    s32_return = product(gate.C, gate.word(gate.G, (3, 4, 5)))
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + i))[0]
              for i in range(352)]
    active_bf = [(i, value) for i, value in enumerate(bf) if value]
    assert len(active_bf) == 3
    first_residual = None
    max_abs = 0
    checked = 0
    old_nonzero = new_nonzero = 0
    scalar_canary = None
    for alpha in range(32):
        for epsilon in range(32):
            beta, sign = C0[epsilon]
            old = gate.vector(alpha, beta, epsilon)
            for u, action in enumerate(scalar_actions):
                spin, value = action[alpha]
                old[32 * u + spin] += scalar * sign * gate.ETA[u] * value
            old_value = sum(value * old[i] for i, value in active_bf)
            new_value = Fraction(0)
            for column, coefficient in coefficients.items():
                if column < 69:
                    source = projected(raw_source(
                        labels[column], alpha, beta, epsilon))
                    new_value += coefficient * sum(value * source[i]
                                                   for i, value in active_bf)
                else:
                    name, copy, order, linear = s32_labels[column - 87]
                    if linear or name == "form0":
                        continue
                    for source_copy, index, source_value in gate.sources(
                            name, epsilon, beta):
                        if source_copy != copy:
                            continue
                        cell = s32.response(name, index, alpha, 0, order,
                                            s32_return)
                        if name == "hook1" and gate.INDEX[name][index][0] != gate.INDEX[name][index][1]:
                            swapped = tuple("b" if label == "a" else
                                            "a" if label == "b" else label
                                            for label in order)
                            cell += s32.response(name, index, alpha, 0,
                                                 swapped, s32_return)
                        new_value += coefficient * source_value * cell
            residual = old_value + new_value
            checked += 1
            old_nonzero += bool(old_value)
            new_nonzero += bool(new_value)
            max_abs = max(max_abs, abs(residual))
            if residual and first_residual is None:
                first_residual = [alpha, beta, epsilon, str(old_value),
                                  str(new_value), str(residual)]
            if (alpha, beta, epsilon) == (14, 0, 0):
                scalar_canary = [old_value, new_value, residual]
    assert checked == 1024
    assert scalar_canary == [0, 0, 0]
    report = {
        "schema": "direct-p04-w320-s32-scalar-active-gauge-v1",
        "passed": first_residual is None,
        "scalar_active_rows_replayed": checked,
        "old_path_nonzero_rows": old_nonzero,
        "new_path_nonzero_rows": new_nonzero,
        "max_abs_residual": str(max_abs),
        "first_residual": first_residual,
        "scalar_canary_14_0_0": [str(value) for value in scalar_canary],
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (SURVIVOR, SOLUTION, OLD_GAUGE, LAYOUT, old_source,
                         Path(gate.__file__), Path(s32.__file__), Path(__file__))
        },
        "scope": "All 1,024 scalar-active gauge seeds at p=e0, old-A3 target (3,4,5), return charge0, using the all11 scalar correction. Together with the 31,744 scalar-inactive replay this covers the complete 32,768 old-gauge coordinate triples for this one output. Other outputs and full off-shell closure remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["passed"], checked, old_nonzero,
          new_nonzero, first_residual)


if __name__ == "__main__":
    main()
