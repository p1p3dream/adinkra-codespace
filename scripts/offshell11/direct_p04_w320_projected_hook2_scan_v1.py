#!/usr/bin/env python3
"""Retry the corrected W320 test on actual projected hook2 inputs."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import direct_p04_w320_mixed_joint_raw87_separator_v1 as old
import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_raw_source_hom_span_v1 import hook_basis
from direct_p04_w320_s32_corrected_reverse_scan_v2 import exact_insert
from direct_p04_w320_w1408_corrected_reverse_scan_v1 import insert_mod
from direct_splitting_p04_w320_projected_gauge_rank_search import projected, source_labels

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREVIOUS = BASE / "w320_corrected_reverse_all_six_scan_v3.json"
OUT = BASE / "w320_projected_hook2_scan_v1.json"
PRIME = 1000000007


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    previous = json.loads(PREVIOUS.read_text())
    assert previous["passed"]
    selected = [(key, [Fraction(value) for value in row])
                for key, row in previous["selected_rows"]
                if not key.startswith("reverse:hook2:")]
    assert len(selected) == 35
    source_basis, augmented_basis = {}, {}
    for key, row in selected:
        assert insert_mod(source_basis, row[:-1]) is not None, key
        assert insert_mod(augmented_basis, row) is not None, key
    solution = json.loads(old.SOLUTION.read_text())
    coefficients = {item["irrep"]:
                    [[int(Fraction(value) * old.DEN) for value in row]
                     for row in item["coefficient_matrix"]]
                    for item in solution["per_irrep"]}
    labels = source_labels()
    layout = json.loads(old.LAYOUT.read_text())["formats"]["QGAUGEP1"]
    source = ROOT / layout["path"]
    assert sha(source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with source.open("rb") as stream, mmap.mmap(
            stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw, offset + 4 * (175 * 352 + i))[0]
              for i in range(352)]
    bf_nonzero = [(i, value) for i, value in enumerate(bf) if value]
    functional_nonzero = []
    for i in range(352):
        unit = [0] * 352
        unit[i] = 1
        value = sum(v * projected(unit)[j] for j, v in bf_nonzero)
        if value:
            functional_nonzero.append((i, value))

    @lru_cache(maxsize=None)
    def raw_row(index, charge):
        return old.reverse_row("hook2", 0, index, charge, labels,
                               coefficients, bf_nonzero, functional_nonzero)

    checked = 0
    contradiction = None
    for j, (vector, exterior) in enumerate(gate.INDEX["hook2"]):
        terms = hook_basis(2, vector, exterior)
        for charge in range(32):
            key = f"projected:hook2:{j}:{charge}"
            row = [sum(weight * raw_row(index, charge)[col]
                       for index, weight in terms) for col in range(88)]
            checked += 1
            pivot = insert_mod(source_basis, row[:-1])
            augmented_pivot = insert_mod(augmented_basis, row)
            if pivot is not None:
                assert augmented_pivot is not None
                selected.append((key, [Fraction(value) for value in row]))
                print("rank", len(source_basis), "projected", checked, key,
                      flush=True)
            elif augmented_pivot is not None:
                exact_basis = {}
                for selected_key, selected_row in selected:
                    status, _, _ = exact_insert(exact_basis, selected_row,
                                                selected_key)
                    assert status != "contradiction", selected_key
                status, provenance, residual = exact_insert(exact_basis, row, key)
                assert status == "contradiction"
                contradiction = {
                    "row": key,
                    "rhs": str(residual),
                    "separator": [[descriptor, str(value)]
                                  for descriptor, value in provenance.items()
                                  if value],
                    "row_values": [str(value) for value in row],
                }
                break
        if contradiction:
            break
    report = {
        "schema": "direct-p04-w320-projected-hook2-scan-v1",
        "passed": True,
        "projected_generators_checked": checked,
        "selected_source_rank_mod_prime": len(source_basis),
        "selected_augmented_rank_mod_prime": len(augmented_basis),
        "selected_rows": [[key, [str(value) for value in row]]
                          for key, row in selected],
        "contradiction": contradiction,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PREVIOUS, old.SOLUTION, old.LAYOUT,
                                      source, Path(old.__file__), Path(__file__))},
        "scope": "Corrected W320 linear envelope on 35 prior physical selected rows and projected hook2 generators at one spatial old-A3 output. It excludes raw coordinate hook2 rows outside the projected 429-dimensional auxiliary source.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, len(source_basis), len(augmented_basis),
          contradiction and (contradiction["row"], contradiction["rhs"]))


if __name__ == "__main__":
    main()
