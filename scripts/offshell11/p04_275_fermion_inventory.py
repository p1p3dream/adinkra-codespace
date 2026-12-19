#!/usr/bin/env python3
"""Exact B5 representation and size preflight for the 275 gauge compensator."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

import count_p04_invariant_channels as c

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "compensator275_fermion_inventory.json"
OLD = BASE / "next_block_rank.json"
X0 = ROOT / "results/direct_splitting_p04_auxiliary_x0_inventory_20261031.json"
GRAPH = BASE / "hook_stf54_275_dvr_rank.json"


def symmetric(k):
    out = Counter()
    for choice in itertools.combinations_with_replacement(c.VECTOR_WEIGHTS, k):
        weight = c.ZERO
        for v in choice:
            weight = c.add(weight, v)
        out[weight] += 1
    return out


def dimension_b5(label):
    rho = [Fraction(x, 2) for x in (9, 7, 5, 3, 1)]
    lam = [sum(label[i:4]) + Fraction(label[4], 2) for i in range(5)]
    u = [lam[i] + rho[i] for i in range(5)]
    dim = Fraction(1)
    for i in range(5):
        dim *= u[i] / rho[i]
        for j in range(i + 1, 5):
            dim *= (u[i] * u[i] - u[j] * u[j]) / (rho[i] * rho[i] - rho[j] * rho[j])
    assert dim.denominator == 1
    return int(dim)


def main():
    vector = c.exterior(1)
    spin_square = sum((c.exterior(k) for k in range(6)), Counter())
    scalar = c.exterior(0)
    a65 = symmetric(2)
    a65.subtract(scalar)
    a275 = symmetric(3)
    a275.subtract(vector)
    assert sum(a65.values()) == 65 and sum(a275.values()) == 275
    w32s = spin_square
    w320s = c.convolve(vector, spin_square)
    w320s.subtract(spin_square)
    w1408s = c.convolve(c.exterior(2), spin_square)
    w1408s.subtract(c.convolve(vector, spin_square))
    w1760s = c.convolve(a65, spin_square)
    w1760s.subtract(w320s)
    w7040s = c.convolve(a275, spin_square)
    w7040s.subtract(w1760s)
    hook429 = c.convolve(vector, c.exterior(2))
    hook429.subtract(vector)
    hook429.subtract(c.exterior(3))
    reps = [("W32", [0, 0, 0, 0, 1], 32, w32s),
            ("W320", [1, 0, 0, 0, 1], 320, w320s),
            ("W1408", [0, 1, 0, 0, 1], 1408, w1408s),
            ("W1760", [2, 0, 0, 0, 1], 1760, w1760s),
            ("W7040", [3, 0, 0, 0, 1], 7040, w7040s)]
    rows = []
    for name, label, dimension, ws in reps:
        assert dimension_b5(label) == dimension
        assert sum(ws.values()) == 32 * dimension
        rows.append({"name": name, "dynkin_label": label, "dimension": dimension,
                     "constant_Hom_S_times_W_to_275": c.invariant_dimension(c.convolve(a275, ws)),
                     "momentum_linear_Hom_S_times_W_to_275": c.invariant_dimension(
                         c.convolve(a275, c.convolve(vector, ws))),
                     "constant_Hom_S_times_W_to_hook429": c.invariant_dimension(
                         c.convolve(hook429, ws)),
                     "momentum_linear_Hom_hook429_to_S_times_W": c.invariant_dimension(
                         c.convolve(hook429, c.convolve(vector, ws)))})
    assert [(row["name"], row["constant_Hom_S_times_W_to_275"]) for row in rows] == [
        ("W32", 0), ("W320", 0), ("W1408", 0), ("W1760", 1), ("W7040", 1)]
    assert next(row for row in rows if row["name"] == "W1760")["constant_Hom_S_times_W_to_hook429"] == 1
    assert next(row for row in rows if row["name"] == "W1760")["momentum_linear_Hom_hook429_to_S_times_W"] == 3
    old = json.loads(OLD.read_text())
    x0 = json.loads(X0.read_text())
    graph = json.loads(GRAPH.read_text())
    assert old["new_boson_dimension"] == 2387 and old["minimal_auxiliary_gauge_rank"] == 352
    assert graph["new_275_graph_component_mod_s_ranks"] == {"65521": 54, "65519": 54}
    assert all(rep["dimension"] != 275 for rep in x0["irreducibles"])
    new_A = 2387 + 275
    gauge_rank = 352 + 54
    quotient = new_A - gauge_rank
    result = {
        "passed": True,
        "bosonic_compensator": {"dimension": 275, "dynkin_label": [3, 0, 0, 0, 0]},
        "gamma_trace_decomposition": "S32 tensor 275 = W1760[20001] plus W7040[30001]",
        "fermion_Hom_rows": rows,
        "X0_old_F_to_275_Hom": 0,
        "new_aux_boson_dimension": new_A,
        "old_aux_gauge_rank_e0": 352,
        "new_constrained_graph_rank_e0_and_generic_null": 54,
        "joint_aux_gauge_rank_e0": gauge_rank,
        "new_aux_quotient_dimension_e0": quotient,
        "A_to_A_old_F_factor_rank_upper_bound": 320,
        "new_fermion_rank_gap_for_A_to_A": quotient - 320,
        "old_physical_boson_dimension": 175,
        "total_boson_quotient_dimension_e0": 175 + quotient,
        "old_fermion_quotient_dimension": 320,
        "total_parity_gap": 175 + quotient - 320,
        "W1760_alone_below_A_rank_gap_by": quotient - 320 - 1760,
        "W1760_plus_W320_above_A_rank_gap_by": 1760 + 320 - (quotient - 320),
        "W1760_plus_W320_below_total_parity_gap_by": (175 + quotient - 320) - (1760 + 320),
        "scope": "Exact character multiplicities and conditional e0 size bounds for original ten-copy A plus one 275 and its primitive 54-parameter gauge graph. Hom availability and dimensions do not prove gauge-compatible X/Y maps, A-A rank, full32 Clifford closure, or physical quotient.",
        "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in (OLD, X0, GRAPH)},
        "source_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    }
    assert quotient == 2256 and result["new_fermion_rank_gap_for_A_to_A"] == 1936
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print([(row["name"], row["constant_Hom_S_times_W_to_275"]) for row in rows], quotient)


if __name__ == "__main__":
    main()
