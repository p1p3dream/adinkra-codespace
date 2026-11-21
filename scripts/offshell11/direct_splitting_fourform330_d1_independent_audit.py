#!/usr/bin/env python3
"""Independent bounded Γ4D low-type and Spin9 grade inventory audit."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_high_independent_audit as high_audit
import direct_splitting_fourform330_scalar_independent_audit as scalar_audit
import direct_splitting_fourform330_first_gate as first
import p06_grade18_h3_type768_character as spin9
import vector_grade14_odd16_n2_probe as n2
import vector_grade14_strict_source_high_row_exact as high
import vector_grade14_transverse_scalar_coordinate_charge_dual as split

ROOT = Path(__file__).resolve().parents[2]
PRIMARY = ROOT / "results/direct_splitting_fourform330_d1_20261031/lowtype.json"
INVENTORY = ROOT / "results/direct_splitting_fourform330_d1_20261031/grade_inventory.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/independent_audit.json"
PAIRS = tuple(itertools.combinations(range(9), 2))
TRIPLES = tuple(itertools.combinations(range(9), 3))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def zadd(x, y):
    return x[0] + y[0], x[1] + y[1]


def zmul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def zscale(x, n):
    return x[0] * n, x[1] * n


def active_residual(source, operator, inverse):
    result = defaultdict(lambda: (0, 0))
    for polarization, column in enumerate(source):
        for (physical, a, b), source_coefficient in column.items():
            for (radical, active), operator_coefficient in operator[polarization].items():
                product = zmul(source_coefficient, operator_coefficient)
                for input_state, physical_coefficient in inverse[physical].items():
                    step, output_state = split.active_word(1 << active, input_state)
                    if step:
                        key = radical, output_state, a, b
                        result[key] = zadd(result[key], zscale(zmul(product, physical_coefficient), step))
    return {key: z for key, z in result.items() if z != (0, 0)}


def radical_residual(source, operator):
    result = defaultdict(lambda: (0, 0))
    for polarization, column in enumerate(source):
        for (physical, a, b), source_coefficient in column.items():
            for (radical, active), operator_coefficient in operator[polarization].items():
                if radical == a or radical == b:
                    continue
                inversions = (radical > a) + (radical > b)
                wedge_sign = -1 if inversions & 1 else 1
                # B is skew: B[active,radical]=-B[radical,active].
                key = active+16, physical, tuple(sorted((radical, a, b)))
                result[key] = zadd(result[key], zscale(zmul(source_coefficient,
                                                              operator_coefficient), -wedge_sign))
    return {key: z for key, z in result.items() if z != (0, 0)}


def incoming_residuals(dual, inverse, coupling, operators):
    transverse = split.read_l(dual)
    needed = {}
    for triple, matrix in coupling.items():
        entries = [(beta, scalar_audit.gaussian(matrix[beta, 0]))
                   for beta in range(16) if matrix[beta, 0]]
        assert len(entries) == 1
        needed[triple] = entries[0]
    source = {beta: [high.act_channel(channel, 44, transverse, inverse)
                     for channel in n2.source_channels(dual, beta)]
              for beta in sorted({x[0] for x in needed.values()})}
    output = [defaultdict(lambda: (0, 0)), defaultdict(lambda: (0, 0))]
    for triple, (beta, sigma) in needed.items():
        for source_index in (0, 1):
            for (a, b), (operator, _) in operators[triple].items():
                for target_spinor, derivative, sign in ((a, b, 1), (b, a, -1)):
                    for packed, source_value in source[beta][source_index].items():
                        step, active_output = split.active_word(1 << derivative, packed >> 8)
                        if step:
                            key = target_spinor, (active_output << 8) | (packed & 255)
                            value = zscale(zmul(zmul(operator, sigma), source_value), sign*step)
                            output[source_index][key] = zadd(output[source_index][key], value)
    return [{key: z for key, z in row.items() if z != (0, 0)} for row in output]


def inventory_replay(gamma, C, h):
    p, n = gamma[1], gamma[6]
    I = np.eye(32, dtype=np.int64)
    bilinear = {
        "36_pnH2": C @ (2*p@n-I) @ h[0] @ h[1],
        "84_pH3": C @ p @ h[0] @ h[1] @ h[2],
        "84_nH3": C @ n @ h[0] @ h[1] @ h[2],
        "126_H4": C @ h[0] @ h[1] @ h[2] @ h[3],
    }
    weights = {"36_pnH2": (2, 2, 0, 0), "84_pH3": (2, 2, 2, 0),
               "84_nH3": (2, 2, 2, 0), "126_H4": (2, 2, 2, 2)}
    radial_degree = {"36_pnH2": 1, "84_pH3": 0,
                     "84_nH3": 2, "126_H4": 1}
    form_degree = {"36_pnH2": 2, "84_pH3": 3,
                   "84_nH3": 3, "126_H4": 4}
    physical_chars = first.physical_characters()
    result = {}
    for name, matrix in bilinear.items():
        blocks = [int(np.count_nonzero(block)) for block in (
            matrix[:16, :16], matrix[:16, 16:],
            matrix[16:, :16], matrix[16:, 16:])]
        expected = {0: [0, 0, 0, 16], 1: [0, 16, 16, 0],
                    2: [16, 0, 0, 0]}[radial_degree[name]]
        assert blocks == expected
        source_N = 3 - radial_degree[name]
        all_multiplicities = {}
        for degree in range(5):
            character = spin9.exterior(spin9.SPINOR, degree)
            all_multiplicities[str(degree)] = {
                kind: spin9.multiplicity(spin9.tensor(rep, character), weights[name])
                for kind, rep in physical_chars.items()}
        multiplicities = all_multiplicities[str(source_N)]
        form_character = spin9.exterior(spin9.VECTOR, form_degree[name])
        n_target = {kind: spin9.multiplicity(spin9.tensor(rep, form_character),
                                             (3, 3, 3, 3))
                    for kind, rep in physical_chars.items()}
        result[name] = {"bilinear_blocks": blocks,
                        "radical_degree": radial_degree[name],
                        "source_N_for_target_N3": source_N,
                        "all_scalar_source_multiplicities_by_N": all_multiplicities,
                        "candidate_multiplicity_by_physical_sector": multiplicities,
                        "candidate_count": sum(multiplicities.values()),
                        "M_image_type_possible": form_degree[name] == 3,
                        "N_image_672_reciprocity_by_spectator": n_target}
    assert [result[name]["candidate_count"] for name in
            ("36_pnH2", "84_pH3", "84_nH3", "126_H4")] == [2, 4, 1, 2]
    return result


def main():
    primary = json.loads(PRIMARY.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert primary["passed"] and inventory["passed"]
    dual = split.charge_dual()
    gamma, C, h = scalar_audit.frame()
    scalar_words, radial = scalar_audit.build_words(gamma, C, h, dual)
    source = [scalar_audit.source_columns("44x36", radial[2]),
              scalar_audit.source_columns("84x84", radial[3])]
    _, inverse = split.read_join()
    active = [active_residual(s, scalar_words, inverse) for s in source]
    radical = [radical_residual(s, scalar_words) for s in source]
    assert [len(x) for x in active] == primary["scalar_active_n2_support"]
    assert [len(x) for x in radical] == primary["scalar_radical_n3_support"]
    isolated = []
    for index in (0, 1):
        key = tuple(primary["scalar_active_n2_rank2_witness"][index][0])
        value = tuple(primary["scalar_active_n2_rank2_witness"][index][1])
        assert active[index][key] == value and key not in active[1-index]
        isolated.append([list(key), list(value)])
    coupling, _, _ = high_audit.source_lie(high_audit.spin16_matrices())
    high_words, _, _ = high_audit.operator_lie(gamma, C, h, dual)
    incoming = incoming_residuals(dual, inverse, coupling, high_words)
    assert [len(x) for x in incoming] == primary["incoming_active_n2_support"]
    left, right, expected_minor = primary["incoming_active_n2_rank2_witness"]
    left, right = tuple(left), tuple(right)
    determinant = zadd(zmul(incoming[0].get(left, (0, 0)),
                            incoming[1].get(right, (0, 0))),
                       tuple(-x for x in zmul(incoming[1].get(left, (0, 0)),
                                              incoming[0].get(right, (0, 0)))))
    assert determinant == tuple(expected_minor) != (0, 0)
    grades = inventory_replay(gamma, C, h)
    assert {name: row["candidate_count"] for name, row in grades.items()} == {
        name: row["N3_relevant_multiplicity"] for name, row in inventory["branches"].items()}
    for name, row in grades.items():
        primary_row = inventory["branches"][name]
        assert row["all_scalar_source_multiplicities_by_N"] == primary_row["scalar_source_multiplicities_by_N"]
        assert row["M_image_type_possible"] == primary_row["M_image_type_possible"]
        assert row["N_image_672_reciprocity_by_spectator"] == primary_row["N_image_672_reciprocity_by_spectator"]
    assert sum(row["candidate_count"] for row in grades.values()) == 9
    receipt = {
        "schema": "direct-splitting-fourform330-d1-independent-audit-v1",
        "passed": True,
        "primary_lowtype_sha256": sha(PRIMARY),
        "primary_grade_inventory_sha256": sha(INVENTORY),
        "scalar_active_n2_support": [len(x) for x in active],
        "scalar_radical_n3_support": [len(x) for x in radical],
        "scalar_disjoint_rank_two_witnesses": isolated,
        "incoming_active_n2_support": [len(x) for x in incoming],
        "incoming_rank_two_minor": list(determinant),
        "N3_candidate_branches": grades,
        "total_candidate_N3_routes": 9,
        "tested_candidate_N3_routes": 2,
        "valid_complete_kernel_or_physical_head_inference": False,
        "scope": "Separate charge-dual B[rad,active] source assembly and skew B[active,rad] sign, active-D N2 and radical-D N3 residual replay, two exact rank-two witnesses, and Spin9 character/block recount of nine candidate N3 scalar routes. Other N1/N3 source channels, higher s corrections, complete ker Γ4D and intrinsic Fhat image remain open. No physical-head theorem.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, INVENTORY, split.GAMMA, split.SCREEN, split.JOIN)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), [len(x) for x in active], [len(x) for x in incoming])


if __name__ == "__main__":
    main()
