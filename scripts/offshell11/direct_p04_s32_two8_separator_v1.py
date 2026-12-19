#!/usr/bin/env python3
"""S32 first-jet columns on the final W1408 two-channel separator."""

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_s32_extension_separator_v1 import source
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SEPARATOR = BASE / "w1408_two_channel_eight_row_obstruction_v1.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v1.json"
S32_SPAN = BASE / "s32_extension_separator_v1.json"
OUT = BASE / "s32_two8_separator_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sparse_input(name, copy, weights, preflight):
    coefficients = defaultdict(Fraction)
    for key, weight in weights:
        if key.startswith("reverse:") or key.startswith("holdout:"):
            _, row_name, row_copy, index, charge = key.split(":")
            if row_name == name and int(row_copy) == copy:
                coefficients[int(index), int(charge), 0] += weight
            continue
        seed = preflight["pivot_rows"][int(key.split(":")[1])]
        if seed["kind"] == "reverse":
            if name == "form3" and seed["copy"] == copy:
                index = gate.INDEX[name].index(tuple(seed["auxiliary_input_triple"]))
                coefficients[index, seed["source_charge"],
                             seed["return_charge"]] += weight
        elif name != "form0":
            for source_copy, index, value in gate.sources(
                    name, seed["old_gauge_spinor"],
                    seed["old_auxiliary_charge"]):
                if source_copy == copy:
                    coefficients[index, seed["source_charge"], 0] += weight * value
    return [(index, source_charge, return_charge, value)
            for (index, source_charge, return_charge), value in coefficients.items()
            if value]


def dual(name, terms, order, return_map):
    total = Fraction(0)
    for index, source_charge, return_charge, weight in terms:
        spin, coefficient = source(name, index, source_charge, order)
        target, sign = return_map[spin]
        if target == return_charge:
            total += weight * coefficient * sign
    return total


def main():
    assert not OUT.exists()
    separator = json.loads(SEPARATOR.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    span = json.loads(S32_SPAN.read_text())
    assert separator["passed"] and preflight["passed"] and span["passed"]
    assert span["linear_outer_envelope_dimension"] == 23
    weights = [(key, Fraction(value)) for key, value in separator["separator"]]
    constant_return = product(gate.C, gate.word(gate.G, (3, 4, 5)))
    linear_return = product(gate.C, gate.word(gate.G, (0, 3, 4, 5)))
    counts = {}
    raw_total = 1  # The scalar constant source is invisible on these rows.
    for name in ("form0", "form1", "form2", "form3",
                 "hook1", "hook2", "hook3"):
        copies = (0, 1) if name in ("form1", "form2", "form3") else (0,)
        for copy in copies:
            terms = sparse_input(name, copy, weights, preflight)
            if name == "form0":
                orders = (("p",),)
            elif name.startswith("form"):
                orders = tuple(itertools.permutations(("A", "p")))
            elif name == "hook1":
                orders = tuple(itertools.permutations(("a", "b", "p")))
            else:
                orders = tuple(itertools.permutations(("A", "i", "p")))
            checked = 0
            for order in orders:
                assert dual(name, terms, order, constant_return) == 0
                checked += 1
            if name in ("form1", "form2", "form3"):
                assert dual(name, terms, ("A",), linear_return) == 0
                checked += 1
            counts[f"{name}:copy{copy}"] = {
                "effective_input_tuples": len(terms),
                "raw_columns_annihilated": checked,
            }
            raw_total += checked
    # The loop covers 37 nontrivial columns, plus the scalar constant column.
    assert raw_total == 38
    report = {
        "schema": "direct-p04-s32-two8-separator-v1",
        "passed": True,
        "raw_S32_columns_annihilated": raw_total,
        "equivariant_S32_first_jet_outer_dimension": 23,
        "per_type_copy_counts": counts,
        "separator_rhs": separator["exact_rhs_combination"],
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SEPARATOR, PREFLIGHT, S32_SPAN,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "The final eight-row separator also annihilates all 38 raw S32 first-jet columns, known to span its 23-channel equivariant outer envelope. Combined with the W320 and W1408 receipts, this excludes their simultaneous specified fixed-arrow/gauge first-jet repair, not other fermions, modified arrows/gauge, higher derivatives, nonlocal maps, other parents or irreducibility.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), raw_total)


if __name__ == "__main__":
    main()
