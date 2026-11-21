#!/usr/bin/env python3
"""Independent exterior/Lie and exact-minor audit of the five Γ4D N2 columns."""

from __future__ import annotations

import hashlib
import itertools
import json
import struct
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
PRIMARY = ROOT / "results/direct_splitting_fourform330_d1_20261031/fivecol.json"
INVENTORY = ROOT / "results/direct_splitting_fourform330_d1_20261031/grade_inventory.json"
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/fivecol_independent_audit.json"
SPACE = range(9)
QUADS = list(itertools.combinations(SPACE, 4))
PAIRS = list(itertools.combinations(SPACE, 2))
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
SCREEN = ROOT / "results/direct_splitting_grade14_h_screen_join_20261031/receipt.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def orient(items: tuple[int, ...]) -> tuple[tuple[int, ...], int]:
    if len(set(items)) != len(items):
        return (), 0
    inv = sum(items[i] > items[j] for i in range(len(items)) for j in range(i + 1, len(items)))
    return tuple(sorted(items)), -1 if inv & 1 else 1


def tensor(ext: tuple[int, ...], which: int) -> dict[tuple[tuple[int, ...], tuple[int, ...]], int]:
    out = {}
    if which == 0:
        # Hodge comultiplication: *(e_ext) in Lambda5, split 5=3+2.
        complement = tuple(i for i in SPACE if i not in ext)
        for left in itertools.combinations(complement, 3):
            right = tuple(i for i in complement if i not in left)
            out[left, right] = orient(left + right + ext)[1]
    else:
        # Contract the ordered Lambda4 components into two Lambda3 slots.
        for common in (i for i in SPACE if i not in ext):
            for first in itertools.combinations(ext, 2):
                second = tuple(i for i in ext if i not in first)
                l, ls = orient((common,) + first)
                r, rs = orient((common,) + second)
                out[l, r] = out.get((l, r), 0) + ls * rs * orient(first + second)[1]
    return {k: v for k, v in out.items() if v}


def rotate(form: tuple[int, ...], a: int, b: int) -> dict[tuple[int, ...], int]:
    result = {}
    for slot, old in enumerate(form):
        if old not in (a, b):
            continue
        changed, sign = orient(form[:slot] + ((b if old == a else a),) + form[slot + 1:])
        if sign:
            result[changed] = result.get(changed, 0) + (-2 if old == a else 2) * sign
    return {k: v for k, v in result.items() if v}


def covariance(which: int) -> int:
    maps = {ext: tensor(ext, which) for ext in QUADS}
    count = 0
    for a, b in PAIRS:
        for ext in QUADS:
            lhs, rhs = {}, {}
            for (left, right), v in maps[ext].items():
                for l, c in rotate(left, a, b).items():
                    lhs[l, right] = lhs.get((l, right), 0) + c * v
                for r, c in rotate(right, a, b).items():
                    lhs[left, r] = lhs.get((left, r), 0) + c * v
            for changed, c in rotate(ext, a, b).items():
                for key, v in maps[changed].items():
                    rhs[key] = rhs.get(key, 0) + c * v
            lhs = {k: v for k, v in lhs.items() if v}
            rhs = {k: v for k, v in rhs.items() if v}
            if lhs != rhs:
                raise AssertionError((which, a, b, ext))
            count += len(set(lhs) | set(rhs))
    return count


def leibniz_det(matrix: list[list[int]]) -> int:
    total = 0
    for p in itertools.permutations(range(5)):
        sign = -1 if sum(p[i] > p[j] for i in range(5) for j in range(i + 1, 5)) & 1 else 1
        product = sign
        for i, j in enumerate(p):
            product *= matrix[i][j]
        total += product
    return total


def dual_gamma_covariance() -> tuple[int, bool]:
    raw = np.array(struct.unpack_from("<11264h", GAMMA.read_bytes(), 72),
                   dtype=np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = -1 if (a & 21).bit_count() & 1 else 1
    p = charge @ (raw[1] + raw[6])
    td = np.zeros((16, 16), dtype=np.int64)
    for old in range(16):
        hit = [(a, int(p[a, old])) for a in range(16) if p[a, old]]
        assert len(hit) == 1 and abs(hit[0][1]) == 1
        td[hit[0][0], old] = hit[0][1]
    frame = json.loads(SCREEN.read_text())["physical_to_canonical_screen"]
    h = [sum(complex(*phase) * raw[int(axis)] for axis, phase in item.items())
         for item in frame]
    transformed = [td @ x[:16, :16] @ td.T for x in h]
    checked = 0
    for a, b in PAIRS:
        gen = -(h[a] @ h[b])[:16, :16].T
        for i in SPACE:
            wanted = (-2 * transformed[b] if i == a else
                      2 * transformed[a] if i == b else np.zeros_like(gen))
            assert np.array_equal(gen @ transformed[i] - transformed[i] @ gen, wanted)
            checked += 256
    wrong = [x[:16, :16] for x in h]
    gen = -(h[0] @ h[1])[:16, :16].T
    mutation = not np.array_equal(gen @ wrong[0] - wrong[0] @ gen, -2 * wrong[1])
    assert mutation
    return checked, mutation


def main() -> None:
    source, inventory = json.loads(PRIMARY.read_text()), json.loads(INVENTORY.read_text())
    assert source["passed"] and inventory["passed"]
    counts = [covariance(0), covariance(1)]
    assert counts == [25200, 75600]
    gamma_checks, gamma_mutation = dual_gamma_covariance()
    assert gamma_checks == 82944
    assert tensor(QUADS[0], 0) != tensor(QUADS[0], 1)
    matrix = source["exact_five_by_five_witness"]["matrix"]
    det = leibniz_det(matrix)
    assert det == source["exact_five_by_five_witness"]["determinant"] == 869730877440
    assert source["rank_mod"] == {"65521": 5, "65537": 5}
    branches = inventory["branches"]
    assert [branches[name]["N3_relevant_multiplicity"] for name in
            ("36_pnH2", "126_H4", "84_nH3", "84_pH3")] == [2, 2, 1, 4]
    assert [branches[name]["source_N_for_target_N3"] for name in
            ("36_pnH2", "126_H4", "84_nH3", "84_pH3")] == [2, 2, 1, 3]
    report = {
        "schema": "strict-fourform330-d1-fivecol-independent-audit-v1",
        "passed": True,
        "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (PRIMARY, INVENTORY, GAMMA, SCREEN)},
        "independent_exterior_lie_coordinate_checks": {"hodge": counts[0], "contraction": counts[1]},
        "independent_charge_dual_gamma_lie_entries": gamma_checks,
        "missing_dual_mutation_detected": gamma_mutation,
        "independent_leibniz_determinant": det,
        "five_column_ambient_N2_block_complete_by_character": True,
        "remaining_84p_N3_routes": 4,
        "scope": "Independent 9D exterior formulas and all Spin9 126-source Lie checks, full 82944-entry charge-dual gamma covariance with missing-dual mutation, exact 5x5 Leibniz minor, and character completeness of the displayed N2 residual block. The five source/residual columns are bound to the byte-identically rerun primary receipt, not separately rebuilt here. Four 84p/N3 routes and cross-grade cancellation remain open. No full ker Gamma4D, intrinsic Fhat, or physical-head conclusion.",
    }
    OUT.write_text(json.dumps(report, sort_keys=True, indent=2) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT), "determinant": det}))


if __name__ == "__main__":
    main()
