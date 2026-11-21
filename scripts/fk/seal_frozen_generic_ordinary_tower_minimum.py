#!/usr/bin/env python3
"""Seal the sharp supplement bound for generic ordinary reach plus polynomial K."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from struct import iter_unpack, unpack_from

import numpy as np

from count_frozen_physical_anchor_packets import dimension, weyl_character
from preflight_frozen_timelike_conditioned_A3 import dimension as d5_dimension, twist
from seal_frozen_ordinary_projective_locus import read
from verify_frozen_timelike_metric_rank import fock_irreps, plus


def inventory(budget):
    origin = (0, 0, 0, 0, 0)
    pending = [origin]
    seen = set()
    allowed, frontier = [], []
    while pending:
        labels = pending.pop()
        if labels in seen:
            continue
        seen.add(labels)
        w = tuple(2 * sum(labels[i:4]) + labels[4] for i in range(5))
        dim = dimension(w)
        if dim > budget:
            frontier.append((dim, labels))
            continue
        allowed.append((dim, labels, w))
        for i in range(5):
            pending.append(tuple(v + int(j == i) for j, v in enumerate(labels)))
    return sorted(allowed), sorted(frontier)


def covers(rows, costs, budget, seed):
    # Stop once all rows are covered. Any feasible inventory includes at
    # least one terminal witness found by this search: some available field
    # in that inventory must cover the current positive residual row.
    visited = set()
    outputs = set()

    def visit(state):
        if state in visited:
            return
        visited.add(state)
        room = budget - sum(x * y for x, y in zip(costs, state, strict=True))
        if room < 0:
            return
        need = []
        for demand, row in rows:
            if sum(x * y for x, y in zip(state, row, strict=True)) >= demand:
                continue
            donors = tuple(i for i, v in enumerate(row) if v and costs[i] <= room)
            if not donors:
                return
            need.append(donors)
        if not need:
            outputs.add(state)
            return
        for j in min(need, key=lambda ids: (len(ids), -min(costs[i] for i in ids), ids)):
            visit(tuple(x + int(i == j) for i, x in enumerate(state)))

    visit(seed)
    return sorted(outputs), len(visited)


def trace_exterior_check(translation):
    g = np.zeros((11, 32, 32), dtype=np.int64)
    for m, columns in zip(g, translation["gamma_columns"], strict=True):
        for a, (b, s) in enumerate(columns):
            m[b, a] = s
    c = g[0]
    assert np.array_equal(c.T, -c) and np.array_equal(c @ c, -np.eye(32, dtype=np.int64))
    records = []
    for a, b in combinations(range(32), 2):
        alt = np.zeros((32, 32), dtype=np.int64)
        alt[a, b], alt[b, a] = 1, -1
        scalar = alt @ c
        vector = sum((-1 if j == 0 else 1) * m @ scalar @ m for j, m in enumerate(g))
        for x, y in zip(*np.nonzero((scalar != 0) | (vector != 0)), strict=True):
            records.append([a, b, int(x), int(y), int(scalar[x, y]), int(vector[x, y])])
    left = next(r for r in records if r[4])
    right = next(r for r in records if left[4] * r[5] != left[5] * r[4])
    determinant = left[4] * right[5] - left[5] * right[4]
    assert determinant
    return dict(exterior_charge_pairs=496, nonzero_comparison_rows=len(records),
                pivot_rows=[left, right], determinant=determinant)


def run(base):
    inputs = {
        "characters": (
            base / "frozen-timelike-complete-ordinary-image-quotient-characters.json",
            "8de139aefb8b079fbe53f50d59a1a0ee33aeef0910681eab32255e19625a9b63",
        ),
        "tower": (
            base / "frozen-gauge-tower-minimum.json",
            "0f2c493d35048870eef30f0ee9bdeac525726982e6d29bca2ecca6d2c8060103",
        ),
        "attaining_appends": (
            base / "global-ordinary-native-exact-appends.json",
            "67696e0bd1ec70b3b8a003bff89352b65e7257575b6a13bd4fa8dd59ce81bbcb",
        ),
        "attaining_section": (
            base / "global-ordinary-native-section-and-graph.json",
            "5efb2f4720048db3ab5d463a380320fdf3d89674448d7d6ca0d6d6cf3b64c031",
        ),
        "translation": (
            base.parent / "physical-fk-unchanged-descendant-prolongation-20261119"
            / "global-translation-20261119.json",
            "a53d22f86dad4833e72c30563a72b866610eb5cd0e58760b97a8bccf3c7c5be4",
        ),
    }
    data = {k: read(f, h) for k, (f, h) in inputs.items()}
    plan_hash = "39f9f534ba7c5edde96b51b9fc68cb33f676b89e5089bda7549853b9c3a52d80"
    plan = (base.parent / "physical-fk-pure-primitive-source-20261119"
            / "strict-A3-formal-plan.bin").read_bytes()
    assert sha256(plan).hexdigest() == plan_hash and plan[:8] == b"FKSTRA31"
    kinds = Counter(row[1] for row in iter_unpack("<7i", plan[12:]))
    assert set(kinds) == {0, 1, 2} and sum(kinds.values()) == unpack_from("<i", plan, 8)[0] == 45705
    a3_weights = {0: 3, 1: 3, 2: 2}  # ordered normalization preserves D=1,p=2
    assert data["tower"]["mandatory_algebraic_three_form_head_components"] == 165
    native = data["attaining_appends"]
    assert native["added_source_dimensions"] == [65, 165, 352] and native["plan_sha256"] == plan_hash
    assert native["new_matter_FK_and_two_stage_source_tower_compositions_zero"]
    assert native["new_columns_all_total_descendant_identities_exact"]
    section = data["attaining_section"]
    assert section["plan_sha256"] == plan_hash
    assert section["native_potential_section_columns_checked"] == 583
    assert section["global_invisible_graph_columns_by_explicit_section_identity"] == 320

    v10 = [tuple(2 * s * int(i == j) for i in range(5)) for j in range(5) for s in (-1, 1)]
    spin = weyl_character((1,) * 5)
    form2 = Counter(plus(a, b) for a, b in combinations(v10, 2))
    fock = [fock_irreps(1, i) for i in range(2)]
    req = []
    for i, block in enumerate(data["characters"]["blocks"]):
        assert block["output_Fock_parity"] == i
        curv = Counter({tuple(z["doubled_highest_weight"]): z["multiplicity"]
                        for z in block["ordinary_component_target_quotient_cokernel"]})
        req.append(curv + twist(fock[i], form2) + twist(fock[1 - i], spin))
    assert list(map(d5_dimension, req)) == [11849697, 11534336]

    allowed, frontier = inventory(582)
    costs = [d for d, _, _ in allowed]
    assert costs == [1, 11, 32, 55, 65, 165, 275, 320, 330, 429, 462]
    supply = []
    for d, labels, w in allowed:
        char = weyl_character(w)
        assert sum(char.values()) == d
        supply.append([twist(fock[i ^ (labels[-1] % 2)], char) for i in range(2)])

    probes = [(0, (6, 6, 6, 0, 0)), (0, (12, 0, 0, 0, 0)),
              (0, (6, 4, 4, 4, 4)), (0, (10, 2, 2, 2, 2))]
    rows = [(req[i][w], tuple(x[i][w] for x in supply)) for i, w in probes]
    assert [r[0] for r in rows] == [1] * 4
    zero = (0,) * len(costs)
    base_cover = tuple(int(d in (65, 165, 320)) for d in costs)
    threeform_seed = tuple(int(d == 165) for d in costs)
    no549, n549 = covers(rows, costs, 549, zero)
    forced581, n581 = covers(rows, costs, 581, threeform_seed)
    assert no549 == [] and forced581 == [base_cover]
    assert all(sum(c * z[i][w] for c, z in zip(base_cover, supply, strict=True)) >= n
               for i, block in enumerate(req) for w, n in block.items())

    # Spin x spin is the sum of the exterior forms of degrees zero through
    # five; this fixes both multiplicity-one small intertwiners and excludes
    # any weight-one route to/from the traceless symmetric 65.
    v11 = v10 + [(0,) * 5]
    forms = Counter()
    for k in range(6):
        for tup in combinations(v11, k):
            forms[tuple(map(sum, zip(*tup, strict=True))) if k else (0,) * 5] += 1
    spin_square = Counter()
    for a, x in spin.items():
        for b, y in spin.items():
            spin_square[plus(a, b)] += x * y
    assert forms == spin_square and forms.total() == 1024
    return dict(
        schema="11d-frozen-ordinary-generic-reach-with-literal-K-minimum-v1",
        scope="Changed free Lorentz supplement, unchanged old extraction; generic full ordinary curvature and exact polynomial ordinary gauges",
        input_sha256={**{k: h for k, (_, h) in inputs.items()}, "strict_A3_plan": plan_hash},
        allowed_B5_irrep_dimensions_and_labels=[[d, labels] for d, labels, _ in allowed],
        pruned_monotone_Weyl_frontier=frontier,
        potential_deficit_dimensions_by_parity=list(map(d5_dimension, req)),
        restricted_weight_probes=[dict(parity=i, weight=w, demand=d, multiplicity_by_irrep=row)
                                  for (i, w), (d, row) in zip(probes, rows, strict=True)],
        strict_A3_plan_record_count_by_kind=kinds,
        strict_gravitino_minimum_operator_weight_by_kind={k: v + 1 for k, v in a3_weights.items()},
        spin_tensor_square_exterior_dimension=forms.total(),
        character_only_capacity_minimum=550,
        states_checked_at_549=n549,
        states_checked_at_581_with_mandatory_threeform=n581,
        all_581_character_feasible_supersets_contain=[65, 165, 320],
        trace_exterior_composition=trace_exterior_check(data["translation"]),
        sharp_minimum_with_exact_polynomial_gauge_tower=582,
        attaining_existing_supplement=[65, 165, 352],
        unchanged_descendant_claim=False,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.base), indent=2, sort_keys=True) + "\n")
