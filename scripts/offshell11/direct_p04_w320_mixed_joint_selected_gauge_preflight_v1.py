#!/usr/bin/env python3
"""Stream selected mixed W320 reverse and fixed-gauge rows modulo one prime."""

import argparse
import functools
import hashlib
import itertools
import json
import mmap
import struct
from fractions import Fraction
from pathlib import Path

from direct_p04_w320_mixed_constant_source_basis_v1 import LABELS, constant_source
from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import response
from direct_splitting_p04_w320_projected_gauge_rank_search import (
    insert_mod, projected, raw_source, source_labels,
)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
COPY0 = BASE / "w320_a3_mixed_reverse_form3_copy0_slice_v1.json"
COPY1 = BASE / "w320_a3_mixed_reverse_form3_copy1_slice_v1.json"
SOURCE_BASIS = BASE / "w320_mixed_constant_source_basis_v1.json"
SOLUTION = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json"
LAYOUT = ROOT / "docs/11d-offshell-work/P00/legacy-layouts.json"
DEN = 38720


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-gauge-rows", type=int, default=31744)
    args = parser.parse_args()
    assert 100 <= args.max_gauge_rows <= 31744
    out = BASE / f"w320_mixed_joint_selected_gauge_preflight_{args.max_gauge_rows}_v1.json"
    assert not out.exists()
    copy0 = json.loads(COPY0.read_text())
    copy1 = json.loads(COPY1.read_text())
    source_basis = json.loads(SOURCE_BASIS.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert all(item["passed"] for item in (copy0, copy1, source_basis, solution))
    assert source_basis["linear_outer_envelope_columns"] == 87
    labels = source_labels()
    assert len(labels) == 69 and len(LABELS) == 9
    layout = json.loads(LAYOUT.read_text())["formats"]["QGAUGEP1"]
    old_source = ROOT / layout["path"]
    assert sha(old_source) == layout["sha256"]
    offset = next(item["offset"] for item in layout["arrays"] if item["name"] == "BF")
    with old_source.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as raw:
        bf = [struct.unpack_from("<i", raw,
              offset + 4 * ((0 * 231 + 175) * 352 + index))[0]
              for index in range(352)]
    bf_nonzero = [(index, value) for index, value in enumerate(bf) if value]
    assert len(bf_nonzero) == 3
    functional = []
    for index in range(352):
        unit = [0] * 352
        unit[index] = 1
        projected_unit = projected(unit)
        functional.append(sum(value * projected_unit[j] for j, value in bf_nonzero))
    functional_nonzero = [(i, value) for i, value in enumerate(functional) if value]
    coefficients = {item["irrep"]: [[int(Fraction(value) * DEN) for value in row]
                                     for row in item["coefficient_matrix"]]
                    for item in solution["per_irrep"]}
    basis = {}
    pivot_rows = []
    old_copy1_times8 = [-54, -18, 0, 0]
    for copy in (0, 1):
        for i, item in enumerate(copy0["pivot_rows"]):
            row = [0] * 88
            source_columns = item["row"][:8]
            source_start = labels.index(("form3", copy, 0))
            assert labels[source_start:source_start + 6] == [
                ("form3", copy, q) for q in range(6)]
            row[source_start:source_start + 6] = source_columns[:6]
            constant_start = 69 + 2 * LABELS.index(("form3", copy))
            row[constant_start:constant_start + 2] = source_columns[6:]
            old_times8 = item["row"][8] if copy == 0 else old_copy1_times8[i]
            row[-1] = -DEN // 8 * old_times8
            pivot = insert_mod(basis, row)
            assert pivot is not None
            pivot_rows.append({"kind": "reverse", "copy": copy,
                               "source_charge": item["source_charge"],
                               "return_charge": item["return_charge"],
                               "auxiliary_input_triple": item["auxiliary_input_triple"],
                               "pivot": pivot, "row": row})
    assert len(basis) == 8

    @functools.lru_cache(maxsize=None)
    def constant_return(name, index, charge):
        return response(constant_source(name, index, charge), (3, 4, 5), 0)

    @functools.lru_cache(maxsize=None)
    def archived_old_return(name, copy, index, charge):
        orders = (gate.FORM_ORDERS if name.startswith("form") else
                  gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
        total = 0
        for q, order in enumerate(orders):
            coefficient = coefficients[name][copy][q]
            if not coefficient:
                continue
            for target_index, value in bf_nonzero:
                u, spin = divmod(target_index, 32)
                got, sign = gate.y_word(name, index, order, u)[charge]
                if got == spin:
                    total += coefficient * sign * value
        return total

    gauge_rows = 0
    rank_progression = []
    first_augmented_pivot = None
    for alpha, beta, epsilon in itertools.product(range(32), repeat=3):
        if gate.form_pair((0,), epsilon)[0] == beta:
            continue  # Scalar old-gauge image is outside this selected preflight.
        row = [0] * 88
        for q, label in enumerate(labels):
            unprojected = raw_source(label, alpha, beta, epsilon)
            row[q] = sum(value * unprojected[index]
                         for index, value in functional_nonzero)
        old = 0
        for name in ("form1", "form2", "form3", "hook1", "hook2", "hook3"):
            terms = gate.sources(name, epsilon, beta)
            for copy, index, value in terms:
                old += value * archived_old_return(name, copy, index, alpha)
            for copy in (0, 1) if name.startswith("form") else (0,):
                start = 69 + 2 * LABELS.index((name, copy))
                for source_copy, index, value in terms:
                    if source_copy == copy:
                        pair = constant_return(name, index, alpha)
                        row[start] += value * pair[0]
                        row[start + 1] += value * pair[1]
        row[-1] = -old
        pivot = insert_mod(basis, row)
        if pivot is not None:
            pivot_rows.append({"kind": "gauge", "source_charge": alpha,
                               "old_auxiliary_charge": beta,
                               "old_gauge_spinor": epsilon,
                               "pivot": pivot, "row": row})
            rank_progression.append([gauge_rows + 1, len(basis), pivot])
            print("pivot", gauge_rows + 1, len(basis), pivot, flush=True)
        gauge_rows += 1
        if pivot == 87:
            first_augmented_pivot = [alpha, beta, epsilon]
            break
        if gauge_rows >= args.max_gauge_rows:
            break
        if gauge_rows % 2000 == 0:
            print("progress", gauge_rows, len(basis), flush=True)
    result = {
        "schema": "direct-p04-w320-mixed-joint-selected-gauge-preflight-v1",
        "passed": True,
        "prime": 1000000007,
        "linear_outer_envelope_columns": 87,
        "selected_reverse_rows": 8,
        "selected_gauge_rows_checked": gauge_rows,
        "scalar_gauge_active_seeds_skipped": "beta = (C Gamma_0 epsilon), one beta per epsilon and source charge",
        "spatial_old_A3_target": [3, 4, 5],
        "gauge_row_return_charge": 0,
        "seeded_reverse_return_charges": sorted({
            item["return_charge"] for item in pivot_rows if item["kind"] == "reverse"
        }),
        "modular_rank": len(basis),
        "first_augmented_pivot": first_augmented_pivot,
        "rank_progression": rank_progression,
        "pivot_rows": pivot_rows,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (COPY0, COPY1, SOURCE_BASIS, SOLUTION, LAYOUT,
                                      old_source, Path(gate.__file__), Path(__file__))},
        "scope": "One-prime preflight of eight selected form3 reverse rows at return charges 0,1,21,30 and streamed old-gauge rows at return charge 0, all at one spatial old-A3 target, using all 87 columns in a linear outer envelope. A modular augmented pivot is only a candidate exact contradiction until rational replay; absence of one is not a solution, exact rank proof or complete gauge check.",
    }
    out.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(out), gauge_rows, len(basis), first_augmented_pivot, flush=True)


if __name__ == "__main__":
    main()
