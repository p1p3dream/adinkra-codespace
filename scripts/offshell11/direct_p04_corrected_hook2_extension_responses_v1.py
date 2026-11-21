#!/usr/bin/env python3
"""Test the corrected W320 hook2 dual against complete S32 and W1408 raw envelopes."""

import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

import direct_p04_s32_extension_independent_v1 as s32
import direct_p04_w1408_full_raw648_separator_v1 as w1408
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SEPARATOR = BASE / "w320_corrected_reverse_all_six_scan_v3.json"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v2.json"
OUT = BASE / "w320_corrected_hook2_s32_w1408_extension_responses_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    separator = json.loads(SEPARATOR.read_text())
    preflight = json.loads(PREFLIGHT.read_text())
    assert separator["passed"] and preflight["passed"]
    dual = [(key, Fraction(value)) for key, value in
            separator["contradiction"]["exact_separator"]]
    assert len(dual) == 17
    s32_results = []
    for name in ("form0", "form1", "form2", "form3", "hook1", "hook2", "hook3"):
        copies = (0, 1) if name.startswith("form") and name != "form0" else (0,)
        for copy in copies:
            sparse = s32.sparse_input(name, copy, dual, preflight)
            orders = (("p",),) if name == "form0" else tuple(itertools.permutations(
                ("A", "p") if name.startswith("form") else
                ("a", "b", "p") if name == "hook1" else ("A", "i", "p")))
            for order in orders:
                value = s32.evaluate(name, copy, order, False, sparse)
                if name == "hook1":
                    swapped = tuple("b" if label == "a" else
                                    "a" if label == "b" else label for label in order)
                    off_diagonal = {
                        key: coefficient for key, coefficient in sparse.items()
                        if gate.INDEX[name][key[0]][0] != gate.INDEX[name][key[0]][1]
                    }
                    value += s32.evaluate(name, copy, swapped, False, off_diagonal)
                s32_results.append([name, copy, list(order), "source1_return0", str(value)])
            if name.startswith("form") and name != "form0":
                value = s32.evaluate(name, copy, ("A",), True, sparse)
                s32_results.append([name, copy, ["A"], "source0_return1", str(value)])
    assert len(s32_results) == 37
    assert sum(Fraction(row[-1]) != 0 for row in s32_results) == 6
    assert [row[-1] for row in s32_results if row[:4] == [
        "hook2", 0, ["A", "p", "i"], "source1_return0"]] == ["-7/10"]

    w1408_results = []
    for name, (constant, _) in w1408.COUNTS.items():
        copies = (0, 1) if name.startswith("form") else (0,)
        for copy in copies:
            sparse = w1408.sparse_input(name, copy, dual, preflight)
            factors = (("A", "x", "y") if name.startswith("form") else
                       ("i", "A", "x", "y"))
            for order in itertools.permutations(factors + ("p",)):
                value = w1408.dual_response(name, sparse, order, 0)
                w1408_results.append([name, copy, list(order), 0, str(value)])
            if constant:
                for order in itertools.permutations(factors):
                    for mode in (1, 2):
                        value = w1408.dual_response(name, sparse, order, mode)
                        w1408_results.append([name, copy, list(order), mode, str(value)])
    assert len(w1408_results) == 648
    assert sum(Fraction(row[-1]) != 0 for row in w1408_results) == 94
    assert [row[-1] for row in w1408_results if row[:4] == [
        "form3", 1, ["A", "x", "y", "p"], 0]] == ["2551/2970"]
    receipt = {
        "schema": "direct-p04-corrected-hook2-extension-responses-v1",
        "passed": True,
        "W320_dual_rhs": separator["contradiction"]["exact_rhs"],
        "S32_raw_columns_checked": len(s32_results),
        "S32_nonzero_responses": 6,
        "S32_responses": s32_results,
        "W1408_raw_columns_checked": len(w1408_results),
        "W1408_nonzero_responses": 94,
        "W1408_responses": w1408_results,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (SEPARATOR, PREFLIGHT, Path(s32.__file__),
                         Path(w1408.__file__), Path(gate.__file__), Path(__file__))
        },
        "scope": "The corrected W320-only dual is broken by S32 and W1408 raw first-jet columns. This does not establish a factorized repair or solve the enlarged joint equations.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(s32_results), 6, len(w1408_results), 94)


if __name__ == "__main__":
    main()
