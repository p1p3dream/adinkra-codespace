#!/usr/bin/env python3
"""Add the 1,024 scalar-active gauge rows to the projected W320 system."""

import hashlib
import json
import mmap
import struct
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

from certify_charge_channel_basis import product
from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS, constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_p04_w320_s32_corrected_reverse_scan_v2 import exact_insert
from direct_p04_w320_w1408_corrected_reverse_scan_v1 import insert_mod
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    projected, raw_source, source_labels,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREVIOUS = BASE / "w320_projected_hook3_scan_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
OUT = BASE / "w320_physical_scalar_gauge_scan_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    previous = json.loads(PREVIOUS.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert previous["passed"] and previous["contradiction"] is None
    assert solution["passed"]
    selected = [(key, [Fraction(value) for value in row])
                for key, row in previous["selected_rows"]]
    source_basis, augmented_basis = {}, {}
    for key, row in selected:
        assert insert_mod(source_basis, row[:-1]) is not None, key
        assert insert_mod(augmented_basis, row) is not None, key
    coefficients = {item["irrep"]:
                    [[int(Fraction(value) * gate.DEN) for value in row]
                     for row in item["coefficient_matrix"]]
                    for item in solution["per_irrep"]}
    gate.COEFF = {name: coefficients[name] for name in
                  ("form1", "form2", "form3", "hook1", "hook2", "hook3")}
    scalar = coefficients["form0"][1][0]
    labels = source_labels()
    assert len(labels) == 69 and len(LABELS) == 9
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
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
    scalar_actions = [product(gate.G[0], gate.G[u]) for u in range(11)]
    C0 = product(gate.C, gate.G[0])

    @lru_cache(maxsize=None)
    def constant_pair(name, index, charge):
        return response(constant_source(name, index, charge), (3, 4, 5), 0)

    checked = 0
    contradiction = None
    for alpha in range(32):
        for epsilon in range(32):
            beta, sign = C0[epsilon]
            old = gate.vector(alpha, beta, epsilon)
            for u, action in enumerate(scalar_actions):
                spin, value = action[alpha]
                old[32 * u + spin] += scalar * sign * gate.ETA[u] * value
            rhs = -sum(value * old[i] for i, value in bf_nonzero)
            row = [0] * 88
            for q, label in enumerate(labels):
                raw = raw_source(label, alpha, beta, epsilon)
                row[q] = sum(value * raw[i] for i, value in functional_nonzero)
            for q, (name, copy) in enumerate(LABELS):
                for source_copy, index, source_value in gate.sources(
                        name, epsilon, beta):
                    if source_copy == copy:
                        pair = constant_pair(name, index, alpha)
                        row[69 + 2 * q] += source_value * pair[0]
                        row[69 + 2 * q + 1] += source_value * pair[1]
            row[-1] = rhs
            key = f"scalar-gauge:{alpha}:{beta}:{epsilon}"
            checked += 1
            pivot = insert_mod(source_basis, row[:-1])
            augmented_pivot = insert_mod(augmented_basis, row)
            if pivot is not None:
                assert augmented_pivot is not None
                selected.append((key, [Fraction(value) for value in row]))
                print("rank", len(source_basis), "scalar", checked, key,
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
        "schema": "direct-p04-w320-physical-scalar-gauge-scan-v1",
        "passed": True,
        "scalar_gauge_rows_checked": checked,
        "selected_source_rank_mod_prime": len(source_basis),
        "selected_augmented_rank_mod_prime": len(augmented_basis),
        "selected_rows": [[key, [str(value) for value in row]]
                          for key, row in selected],
        "contradiction": contradiction,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PREVIOUS, SOLUTION, LAYOUT, source,
                                      Path(gate.__file__), Path(__file__))},
        "scope": "Corrected W320 87-column linear envelope on physical projected hook rows, all 31,744 scalar-inactive gauge rows via previous preflight, and all 1,024 scalar-active old-gauge rows at one spatial old-A3 output. Factorization and other outputs are separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, len(source_basis), len(augmented_basis),
          contradiction and (contradiction["row"], contradiction["rhs"]))


if __name__ == "__main__":
    main()
