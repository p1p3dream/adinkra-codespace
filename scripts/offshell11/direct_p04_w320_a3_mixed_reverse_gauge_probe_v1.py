#!/usr/bin/env python3
"""Check one old-gauge seed against the explicit mixed reverse-only solution."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w320_a3_mixed_reverse_form3_slice_v1 import constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import projected, raw_source
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
COPY0 = BASE / "w320_a3_mixed_reverse_form3_copy0_slice_v1.json"
COPY1 = BASE / "w320_a3_mixed_reverse_form3_copy1_slice_v1.json"
OUT = BASE / "w320_a3_mixed_reverse_gauge_probe_v1.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    assert json.loads(COPY0.read_text())["passed"]
    assert json.loads(COPY1.read_text())["passed"]
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    target_boson = 175
    return_charge = source_charge = old_gauge_charge = 0
    gauge_spinor = 14
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = []
        for index in range(352):
            value = struct.unpack_from("<i", raw,
                offset + 4 * ((return_charge * 231 + target_boson) * 352 + index))[0]
            if value:
                bf.append((index, value))
    assert len(bf) == 3
    solution = json.loads(SOLUTION.read_text())
    assert solution["passed"]
    old_contributions = {}
    for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3"):
        source_terms = gate.sources(name, gauge_spinor, old_gauge_charge)
        form = next(item for item in solution["per_irrep"] if item["irrep"] == name)
        orders = (gate.FORM_ORDERS if name.startswith("form") else
                  gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
        value = Fraction(0)
        for copy, j, source_value in source_terms:
            for q, order in enumerate(orders):
                coefficient = Fraction(form["coefficient_matrix"][copy][q])
                if not coefficient:
                    continue
                for index, return_value in bf:
                    u, spin = divmod(index, 32)
                    old_spin, sign = gate.y_word(name, j, order, u)[source_charge]
                    if old_spin == spin:
                        value += source_value * coefficient * sign * return_value
        old_contributions[name] = str(value)
    assert old_contributions == {
        "form1": "-81/10", "form2": "-3", "form3": "9/2",
        "hook1": "0", "hook2": "18/5", "hook3": "3"}
    assert gate.form_pair((0,), gauge_spinor)[0] != old_gauge_charge
    assert sum(Fraction(value) for value in old_contributions.values()) == 0
    gauge_image = gate.sources("form3", gauge_spinor, old_gauge_charge)
    coefficients = [
        ([Fraction(-3, 88), Fraction(-3, 8), Fraction(-75, 88)], Fraction(3, 44)),
        ([Fraction(45, 176), Fraction(63, 176), Fraction(45, 176)], Fraction(63, 88)),
    ]
    copy_rows = []
    for copy, (linear_source_coefficients, linear_return_times_constant_source) in enumerate(coefficients):
        zero_return_times_linear_source = sum(
            coefficient * sum(value * projected(raw_source(
                ("form3", copy, q), source_charge,
                old_gauge_charge, gauge_spinor))[index]
                for index, value in bf)
            for q, coefficient in enumerate(linear_source_coefficients))
        combined_constant_source = [0] * 352
        for source_copy, j, value in gauge_image:
            if source_copy == copy:
                projected_source = constant_source(gate.INDEX["form3"][j], source_charge)
                for index, coefficient in enumerate(projected_source):
                    combined_constant_source[index] += value * coefficient
        linear_return_times_source = (linear_return_times_constant_source
                                      * response(combined_constant_source,
                                                 (3, 4, 5), return_charge)[0])
        copy_rows.append({
            "copy": copy,
            "degree_zero_return_times_degree_one_source": str(zero_return_times_linear_source),
            "degree_one_return_times_degree_zero_source": str(linear_return_times_source),
            "sum": str(zero_return_times_linear_source + linear_return_times_source),
        })
    assert copy_rows == [
        {"copy": 0, "degree_zero_return_times_degree_one_source": "171/44",
         "degree_one_return_times_degree_zero_source": "27/44", "sum": "9/2"},
        {"copy": 1, "degree_zero_return_times_degree_one_source": "567/22",
         "degree_one_return_times_degree_zero_source": "-567/22", "sum": "0"},
    ]
    result = {
        "schema": "direct-p04-w320-a3-mixed-reverse-gauge-probe-v1",
        "passed": True,
        "momentum": "e0",
        "gauge_seed": {"new_source_charge": source_charge,
                       "old_auxiliary_charge": old_gauge_charge,
                       "old_gauge_spinor": gauge_spinor},
        "return_charge": return_charge,
        "spatial_old_A3_output": {"boson": target_boson, "triple": [3, 4, 5]},
        "copy_contributions": copy_rows,
        "archived_old_path_gauge_contributions": old_contributions,
        "archived_old_path_gauge_residual": "0",
        "particular_reverse_only_solution_gauge_residual": "9/2",
        "consequence": "The displayed particular mixed reverse-only identity does not preserve this fixed old gauge seed. This does not exclude other points in the reverse-solution affine space or contributions from other auxiliary irreps.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (COPY0, COPY1, SOLUTION, LAYOUT, old_source,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "One selected old-gauge seed and one particular reverse-only mixed solution, not a full joint gauge/reverse feasibility test.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), result["particular_reverse_only_solution_gauge_residual"])


if __name__ == "__main__":
    main()
