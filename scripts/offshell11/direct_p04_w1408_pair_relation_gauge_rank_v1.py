#!/usr/bin/env python3
"""Selected old-gauge rank of the six W1408 pair-return relations."""

import hashlib
import json
from functools import lru_cache
from pathlib import Path

import p04_aux_mixed_y_gauge_gate as gate
from direct_p04_w1408_a3_return_inventory_v1 import returns
from direct_p04_w1408_nonold_joint_source_screen_v2 import MATCH
from direct_p04_w1408_nonold_source_screen_v1 import insert_exact
from direct_p04_w1408_raw_source_hom_span_v1 import source
from direct_p04_w320_w1408_corrected_selected_basis_v1 import basis_columns

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SPAN = BASE / "w1408_raw_source_hom_span_v1.json"
FIRST = BASE / "w1408_full_firstjet_nonold_quotient_v1.json"
OUT = BASE / "w1408_pair_relation_gauge_rank_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    span, first = [json.loads(path.read_text()) for path in (SPAN, FIRST)]
    assert span["passed"] and first["passed"]
    columns = basis_columns(span)
    orders = {}
    types = []
    for name in MATCH:
        for copy in ((0, 1) if name.startswith("form") else (0,)):
            constant = [order for n, c, order, mode in columns
                        if n == name and c == copy and mode == 1]
            linear = [order for n, c, order, mode in columns
                      if n == name and c == copy and mode == 0]
            assert len(constant) == 1
            orders[name, copy] = (constant[0], linear[MATCH[name]])
            types.append((name, copy))
    assert len(types) == 6

    @lru_cache(maxsize=None)
    def response(name, index, alpha):
        constant, linear = orders[name, 0]
        pair_source = source(name, [(index, 1)], alpha, constant)
        linear_source = source(name, [(index, 1)], alpha, linear)
        value = 180 * (returns(pair_source, 0)[1] -
                       returns(linear_source, 0)[0])
        assert value.denominator == 1
        return int(value)

    basis = {}
    witnesses = []
    checked = 0
    nonzero_rows = 0
    for epsilon in range(32):
        for beta in range(32):
            gauge = {name: gate.sources(name, epsilon, beta) for name in MATCH}
            for alpha in range(32):
                row = []
                for name, copy in types:
                    row.append(sum(weight * response(name, index, alpha)
                                   for source_copy, index, weight in gauge[name]
                                   if source_copy == copy))
                checked += 1
                nonzero_rows += any(row)
                pivot = insert_exact(basis, row)
                if pivot is not None:
                    witnesses.append({"old_gauge_triple": [alpha, beta, epsilon],
                                      "row_scaled_180": row, "pivot": pivot})
                    print("rank", len(basis), "triple", alpha, beta, epsilon,
                          "row", row, flush=True)
                if len(basis) == len(types):
                    break
            if len(basis) == len(types):
                break
        if len(basis) == len(types):
            break
    report = {
        "schema": "direct-p04-w1408-pair-relation-gauge-rank-v1",
        "passed": True,
        "pair_relation_columns": [[name, copy] for name, copy in types],
        "selected_old_gauge_charge_triples_checked": checked,
        "nonzero_selected_rows": nonzero_rows,
        "exact_selected_gauge_rank": len(basis),
        "selected_witnesses": witnesses,
        "cached_generator_charge_responses": response.cache_info().currsize,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPAN, FIRST, Path(__file__))},
        "scope": "Exact old-gauge source input and old-A3 output (3,4,5), charge 0, for each of the six pair-gamma-minus-matched-degree-one first-jet quotient relations. Full rank needs only selected rows; lower rank is not complete unless all 32^3 triples were checked. Nonzero gauge output could still be canceled by old-fermion or other new-field contributions, so this is not a no-go for a gauge graph.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), len(basis), checked, response.cache_info().currsize)


if __name__ == "__main__":
    main()
