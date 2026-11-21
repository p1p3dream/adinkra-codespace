#!/usr/bin/env python3
"""Pull two exact guided j5 duals back to all 46 lower-liftable sources."""

from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as guided_ops
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import (
    determinant, pair, q, row_rank,
)

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    bindings = {}

    def read(name):
        path = BASE / name
        bindings[name] = digest(path)
        return json.loads(path.read_text())

    exact = read("theta12_j5_guided_exact_v1.json")
    guided = read("theta12_j5_guided_p3_v1.json")
    j3 = read("theta10_j3_scalar_46d_v1.json")
    rel = read("theta10_j0123_lift_relation_basis.json")
    gate = read("theta10_whole50_full_j4_gate_v3.json")
    assert exact["passed"] and guided["passed"] and j3["passed"]
    duals = [{row: q(value) for row, value in item["rows"]}
             for item in exact["two_target_duals"]]
    assert len(duals) == 2
    source_labels = [tuple(x) for x in rel["source_labels"]]
    correction_labels = [tuple(x) for x in rel["correction_labels"]]
    assert len(source_labels) == 650 and len(correction_labels) == 249
    correction_pullbacks = [{} for _ in duals]
    leading_pullbacks = [{} for _ in duals]
    for branch in ("36", "84p", "84n", "126"):
        for target, offset, count in (("16", 0, 72), ("128", 72, 106)):
            source = read(f"theta10_momentum_pullback_k4_{branch}_j4_{target}.json")
            correction = read(f"theta12_adjoint_k4_{branch}_j4_{target}.json")
            for dual_index, dual in enumerate(duals):
                weights = [(dual.get(392 + 2 * (offset + row), Fraction(0)),
                            dual.get(392 + 2 * (offset + row) + 1, Fraction(0)))
                           for row in range(count)]
                for copy, values in enumerate(source["projected_momentum_values_rational_pairs"]):
                    total = sum(wr * q(value[0]) + wi * q(value[1])
                                for (wr, wi), value in zip(weights, values)
                                if wr or wi)
                    if total:
                        leading_pullbacks[dual_index][(4, branch, copy)] = (
                            leading_pullbacks[dual_index].get((4, branch, copy), Fraction(0)) + total)
                for copy, values in enumerate(correction["projected_d0_values_rational_pairs"]):
                    total = sum(wr * q(value[0]) + wi * q(value[1])
                                for (wr, wi), value in zip(weights, values)
                                if wr or wi)
                    if total:
                        correction_pullbacks[dual_index][(4, branch, copy)] = (
                            correction_pullbacks[dual_index].get((4, branch, copy), Fraction(0)) + total)
    # The complete j5 part is evaluated by adjointing the two target duals
    # once, then pairing those source covectors with every k5 highest copy.
    spinor, inverse_spinor = guided_ops.source_maps()
    masks, _ = guided_ops.target_masks(spinor, 3)
    assert masks == guided["target_masks"]
    _, inverse_action = guided_ops.batch.probe.actions()
    pre = read("theta12_lift_preflight.json")
    paction = {rho: (beta, psign)
               for beta, rho, psign in pre["momentum_active_spinor_entries"]}
    source_responses = [{} for _ in duals]
    query_counts = {}
    for typ, branch in guided_ops.BRANCHES:
        path = BASE / f"theta10_source_highest_fast_k5_{typ}.json"
        if not path.exists():
            path = BASE / f"theta10_source_highest_k5_{typ}.json"
        bindings[path.name] = digest(path)
        highest = json.loads(path.read_text())
        query = guided_ops.query(masks, "momentum", typ, branch,
                                 inverse_action, spinor, inverse_spinor, paction)
        operators, _ = guided_ops.extops.basis(typ)
        source_covectors = [defaultdict(Fraction) for _ in duals]
        key_count = 0
        for ext, by_key in query.items():
            for key, rows in by_key.items():
                key_count += 1
                reduced = [sum(dual.get(748 + 2 * row, Fraction(0)) * re +
                               dual.get(748 + 2 * row + 1, Fraction(0)) * im
                               for row, (re, im) in rows.items())
                           for dual in duals]
                if not any(reduced):
                    continue
                for word, operator in operators[ext].items():
                    for prior, orientation in guided_ops.momentum.adjoint_word(key, word).items():
                        for i, value in enumerate(reduced):
                            if value:
                                source_covectors[i][prior] += operator * orientation * value
        query_counts[branch] = key_count
        for copy, vector in enumerate(highest["basis"]):
            for i, covector in enumerate(source_covectors):
                value = sum(Fraction(coefficient) * covector.get(
                    (tuple(radical), tuple(active)), Fraction(0))
                            for radical, active, coefficient in vector)
                if value:
                    source_responses[i][(5, branch, copy)] = value
    # Evaluate j4 part on all 50 archived lower-compatible relations.
    lower_responses = [[Fraction(0) for _ in range(50)] for _ in duals]
    for relation_index, entries in enumerate(rel["fifty_joint_relations"]):
        entries = {index: q(value) for index, value in entries}
        for index, weight in entries.items():
            if index < 249:
                k, _, branch, copy = correction_labels[index]
                if k != 4:
                    continue
                for i in range(2):
                    lower_responses[i][relation_index] += weight * correction_pullbacks[i].get(
                        (4, branch, copy), Fraction(0))
            else:
                for source, coefficient in rel["p0_kernel_vectors"][index - 249]:
                    k, _, branch, copy = source_labels[source]
                    if k != 4:
                        continue
                    for i in range(2):
                        lower_responses[i][relation_index] += (
                            weight * q(coefficient) * leading_pullbacks[i].get(
                                (4, branch, copy), Fraction(0)))
    pivots = gate["obstruction_pivot_relation_indices"]
    obstruction = [{index: q(value) for index, value in row}
                   for row in gate["obstruction_rows_on_50"]]
    free = [i for i in range(50) if i not in pivots]
    assert len(free) == 46
    responses = [[Fraction(0) for _ in range(46)] for _ in duals]
    for column, relation_index in enumerate(free):
        for i in range(2):
            value = lower_responses[i][relation_index]
            for row, pivot in zip(obstruction, pivots):
                value -= row.get(relation_index, Fraction(0)) * lower_responses[i][pivot]
            for source, coefficient in j3["leading_source_vectors"][column]:
                k, _, branch, copy = source_labels[source]
                if k == 5:
                    value += q(coefficient) * source_responses[i].get(
                        (5, branch, copy), Fraction(0))
            responses[i][column] = value
    expected = [[q(value) for value in row["pairings"]]
                for row in exact["two_target_duals"]]
    assert [[responses[i][column] for column in (6, 7)] for i in range(2)] == expected
    scalar = [[q(value) for value in j3["j3_scalar_real_imag_rows_on_46"][row]]
              for row in (0, 2)]
    rank_dual, _, dual_pivots = row_rank(responses)
    rank_joined, _, joined_pivots = row_rank(responses + scalar)
    assert rank_dual == 2
    # Produce source combinations in ker(two duals) with scalar output.
    pivot0, pivot1 = dual_pivots
    pdet = responses[0][pivot0] * responses[1][pivot1] - responses[0][pivot1] * responses[1][pivot0]
    assert pdet
    survivors = []
    for column in range(46):
        if column in dual_pivots:
            continue
        alpha = (responses[0][column] * responses[1][pivot1] -
                 responses[1][column] * responses[0][pivot1]) / pdet
        beta = (responses[1][column] * responses[0][pivot0] -
                responses[0][column] * responses[1][pivot0]) / pdet
        vector = {column: Fraction(1), pivot0: -alpha, pivot1: -beta}
        out = [sum(value * scalar[row][index] for index, value in vector.items())
               for row in range(2)]
        assert all(sum(value * responses[row][index] for index, value in vector.items()) == 0
                   for row in range(2))
        if any(out):
            survivors.append((vector, out))
    scalar_rank_on_dual_kernel = row_rank(
        [[out[i] for _, out in survivors] for i in range(2)])[0] if survivors else 0
    report = {
        "schema": "direct-splitting-fourform330-theta12-j5-guided-whole46-pullback-v1",
        "passed": True,
        "necessary_leading_dimension": 46,
        "guided_dual_rank_on_46": rank_dual,
        "guided_dual_plus_j3_scalar_rank_on_46": rank_joined,
        "j3_scalar_rank_on_guided_dual_kernel": scalar_rank_on_dual_kernel,
        "guided_dual_rows_on_46": [[pair(value) for value in row] for row in responses],
        "j3_scalar_rows_on_46": [[pair(value) for value in row] for row in scalar],
        "dual_pivot_columns": dual_pivots,
        "combined_pivot_columns": joined_pivots,
        "first_scalar_positive_guided_kernel_sources": [
            {"coefficients": [[index, pair(value)] for index, value in sorted(vector.items())],
             "j3_scalar": [pair(value) for value in out]}
            for vector, out in survivors[:2]],
        "query_key_counts": query_counts,
        "bindings": bindings,
        "boundary": "Exact pullback of two 17-mask j5 duals on the full 46D lower-compatible source space. A scalar-positive survivor of these duals is only a necessary escape; other j5 target rows and complete first-lift equations remain open.",
    }
    out = BASE / "theta12_j5_guided_whole46_pullback_v1.json"
    out.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(out.relative_to(ROOT)), "sha256": digest(out),
                      "dual_rank": rank_dual, "joint_rank": rank_joined,
                      "scalar_on_kernel": scalar_rank_on_dual_kernel,
                      "first_survivors": report["first_scalar_positive_guided_kernel_sources"]}),
          flush=True)


if __name__ == "__main__":
    main()
