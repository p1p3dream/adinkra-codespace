#!/usr/bin/env python3
"""Stream corrected mixed-W320 reverse rows after the full gauge preflight."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

import direct_p04_w320_mixed_joint_raw87_separator_v1 as old
from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    insert_mod, projected, source_labels,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREFLIGHT = BASE / "w320_mixed_joint_selected_gauge_preflight_31744_v2.json"
OUT = BASE / "w320_corrected_reverse_all_six_scan_v3.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    preflight = json.loads(PREFLIGHT.read_text())
    solution = json.loads(old.SOLUTION.read_text())
    assert preflight["passed"] and solution["passed"]
    labels = source_labels()
    assert len(labels) == 69 and len(LABELS) == 9
    layout = json.loads(old.LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * ((0 * 231 + 175) * 352 + i))[0]
              for i in range(352)]
    bf_nonzero = [(i, v) for i, v in enumerate(bf) if v]
    functional_nonzero = []
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        value = sum(v * projected(unit)[j] for j, v in bf_nonzero)
        if value:
            functional_nonzero.append((i, value))
    coefficients = {
        item["irrep"]: [[int(Fraction(value) * old.DEN) for value in row]
                         for row in item["coefficient_matrix"]]
        for item in solution["per_irrep"]
    }
    basis, augmented_basis = {}, {}
    selected = []
    for i, item in enumerate(preflight["pivot_rows"]):
        row = item["row"]
        assert insert_mod(basis, row[:87]) is not None
        assert insert_mod(augmented_basis, row) is not None
        selected.append((f"seed:{i}", row))
    assert len(basis) == 19
    checked = 0
    contradiction = None
    types = ("form0", "form1", "form2", "form3", "hook1", "hook2", "hook3")
    for name in types:
        copies = (0, 1) if name.startswith("form") and name != "form0" else (0,)
        for copy in copies:
            for j in range(1 if name == "form0" else len(gate.INDEX[name])):
                for charge in range(32):
                    key = f"reverse:{name}:{copy}:{j}:{charge}"
                    row = old.reverse_row(name, copy, j, charge, labels,
                                          coefficients, bf_nonzero,
                                          functional_nonzero)
                    checked += 1
                    pivot = insert_mod(basis, row[:87])
                    augmented_pivot = insert_mod(augmented_basis, row)
                    if pivot is not None:
                        assert augmented_pivot is not None
                        selected.append((key, row))
                        if len(basis) % 10 == 0:
                            print("source rank", len(basis), "checked", checked,
                                  "last", key, flush=True)
                    elif augmented_pivot is not None:
                        exact_basis = {}
                        for selected_key, selected_row in selected:
                            status, _, _ = old.exact_insert(
                                exact_basis, selected_row, selected_key)
                            assert status != "contradiction"
                        status, provenance, residual = old.exact_insert(
                            exact_basis, row, key)
                        if status == "contradiction":
                            contradiction = (key, row, provenance, residual)
                            break
                        assert status == "dependent", (key, status)
                if contradiction:
                    break
            if contradiction:
                break
        if contradiction:
            break
    result = {
        "schema": "direct-p04-w320-corrected-reverse-all-six-scan-v3",
        "passed": True,
        "reverse_rows_checked": checked,
        "types_scanned": list(types),
        "selected_source_rank_mod_prime": len(basis),
        "contradiction_found": contradiction is not None,
        "selected_row_count_before_contradiction": len(selected),
        "selected_rows": [[key, row] for key, row in selected],
        "contradiction": None if contradiction is None else {
            "key": contradiction[0],
            "row": contradiction[1],
            "exact_separator": [[key, str(value)] for key, value in
                                contradiction[2].items() if value],
            "exact_rhs": str(contradiction[3]),
        },
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (PREFLIGHT, old.SOLUTION, old.LAYOUT, source,
                         Path(old.__file__), Path(__file__))
        },
        "scope": "Corrected old-gauge preflight plus streamed reverse rows at charge0, old A3 output 175, p=e0, in the 87-column linear outer envelope. A contradiction excludes only that bounded envelope; no contradiction leaves untested reverse rows and other fermion families open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, len(basis), result["contradiction"] and
          (result["contradiction"]["key"], result["contradiction"]["exact_rhs"]))


if __name__ == "__main__":
    main()
