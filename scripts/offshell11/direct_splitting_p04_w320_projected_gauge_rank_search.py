#!/usr/bin/env python3
"""Search exact fixed-gauge constraints on the raw W320 auxiliary source envelope."""

import argparse
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p04_aux_mixed_y_gauge_gate as gate
from p04_aux330_composition_screen import ETA

BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
PREVIOUS = BASE / "w320_allaux_gauge_selected_exact_v1.json"
INJECTION = BASE / "w320_spatial_return_injection_v1.json"
PRIME = 1000000007


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def insert_mod(basis, original):
    row = {i: value % PRIME for i, value in enumerate(original) if value % PRIME}
    while row:
        pivot = min(row)
        if pivot not in basis:
            inverse = pow(row[pivot], -1, PRIME)
            basis[pivot] = {i: value * inverse % PRIME for i, value in row.items()}
            return pivot
        factor = row.pop(pivot)
        for i, value in basis[pivot].items():
            if i != pivot:
                updated = (row.get(i, 0) - factor * value) % PRIME
                if updated:
                    row[i] = updated
                else:
                    row.pop(i, None)
    return None


def rank_exact(rows):
    basis = {}
    for original in rows:
        row = [Fraction(x) for x in original]
        for pivot in sorted(basis):
            if row[pivot]:
                factor = row[pivot]
                row = [x - factor * y for x, y in zip(row, basis[pivot])]
        pivot = next((i for i, value in enumerate(row) if value), None)
        if pivot is not None:
            factor = row[pivot]
            basis[pivot] = [value / factor for value in row]
    return len(basis)


def source_labels():
    labels = [("form0", 0, 0)]
    labels += [(name, copy, q) for name in ("form1", "form2", "form3")
               for copy in (0, 1) for q in range(6)]
    labels += [(name, 0, q) for name, orders in
               (("hook1", gate.H1_ORDERS), ("hook2", gate.HOOK_ORDERS),
                ("hook3", gate.HOOK_ORDERS)) for q in range(len(orders))]
    assert len(labels) == 69
    return labels


def raw_source(label, alpha, beta, epsilon):
    name, copy, order_index = label
    out = [0] * 352
    if name == "form0":
        got, sign = gate.form_pair((0,), epsilon)
        if got == beta:
            out[alpha] = sign
    else:
        orders = (gate.FORM_ORDERS if name.startswith("form") else
                  gate.H1_ORDERS if name == "hook1" else gate.HOOK_ORDERS)
        for kind, index, value in gate.sources(name, epsilon, beta):
            if kind == copy:
                gate.accumulate_y(out, name, index, orders[order_index], alpha, value)
    return out


def projected(source):
    result = [11 * value for value in source]
    for index, value in enumerate(source):
        if not value:
            continue
        vector, spin = divmod(index, 32)
        target, sign = gate.G[vector][spin]
        for other in range(11):
            final, other_sign = gate.G[other][target]
            result[32 * other + final] -= value * sign * ETA[other] * other_sign
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-tuples", type=int, default=100)
    args = parser.parse_args()
    assert 10 <= args.max_tuples <= 32768
    previous = json.loads(PREVIOUS.read_text())
    injection = json.loads(INJECTION.read_text())
    assert previous["passed"] and injection["passed"] and injection["rational_rank"] == 320
    labels = source_labels()
    assert previous["labels"] == [list(item) for item in labels]
    reverse = [int(value) for value in previous["reverse_row"]]
    tuples = [tuple(value) for value in previous["gauge_tuples"]]
    seen = set(tuples)
    for triple in itertools.product(range(32), repeat=3):
        if triple not in seen:
            tuples.append(triple)
            seen.add(triple)
        if len(tuples) >= args.max_tuples:
            break
    basis = {}
    pivot_rows = []
    progression = []
    exact_obstruction = False
    for index, triple in enumerate(tuples):
        columns = [projected(raw_source(label, *triple)) for label in labels]
        assert all(len(column) == 352 for column in columns)
        for coordinate in range(352):
            row = [column[coordinate] for column in columns]
            pivot = insert_mod(basis, row)
            if pivot is not None:
                pivot_rows.append([list(triple), coordinate, pivot, row])
        if index < 10 or (index + 1) % 10 == 0:
            progression.append([list(triple), len(basis)])
            print(index + 1, triple, len(basis), flush=True)
        if insert_mod(dict(basis), reverse) is None:
            selected = [item[3] for item in pivot_rows]
            exact_obstruction = rank_exact(selected + [reverse]) == rank_exact(selected)
            if exact_obstruction:
                print("exact reverse obstruction at tuple", index + 1, flush=True)
                break
    out = BASE / f"w320_projected_gauge_rank_search_{args.max_tuples}_v1.json"
    assert not out.exists()
    report = {
        "schema": "direct-splitting-p04-w320-projected-gauge-rank-search-v1",
        "passed": True,
        "tuples_checked": index + 1,
        "projected_gauge_rank_mod_prime": len(basis),
        "prime": PRIME,
        "reverse_in_exact_selected_rowspan": exact_obstruction,
        "rank_progression": progression,
        "pivot_rows": pivot_rows,
        "reverse_row": reverse,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PREVIOUS, INJECTION, Path(gate.__file__), Path(__file__))},
        "scope": "Fixed p=e0 old-gauge spatial quotient, one W320 and the 69 raw auxiliary source channels. Projected source rows are 11P320 M K_A. A true reverse-row inclusion excludes this raw-envelope repair with fixed old return; a false result is only a bounded non-obstruction. Other fermions, modified gauge maps and full closure are outside the test.",
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(out), out.relative_to(ROOT), flush=True)


if __name__ == "__main__":
    main()
