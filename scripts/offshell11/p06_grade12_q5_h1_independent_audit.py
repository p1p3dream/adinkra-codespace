#!/usr/bin/env python3
"""Independent filtered-rotor and selected-row audit of grade12 first h1 gate."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as pbw_api
import p06_grade24_h3_right_q_type768_probe as fhat_api
import p06_selector_split_to_unit_fock_adapter as basis_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_selector_exterior_block_rotor import transform as block_transform

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
GATE = P06 / "actual-image-curvature-fourform-grade12-q5-h1-selector-gate.json"
JETS = P06 / "actual-image-curvature-fourform-grade12-q5-h1-filtered-jets.json"
N0 = P06 / "actual-image-selector-n0-total768-highest-physical-sources.json"
FULL = P06 / "actual-image-curvature-fourform-grade12-full29-stream-rank.json"
INVENTORY = P06 / "actual-image-curvature-fourform-grade12-regular-hom-inventory.json"
OUT = P06 / "actual-image-curvature-fourform-grade12-q5-h1-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, magic):
    blob = path.read_bytes()
    assert blob[:8] == magic
    count = struct.unpack_from("<I", blob, 8)[0]
    assert len(blob) == 12 + 12 * count
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * k) for k in range(count))


def one_radical_exterior(source, matrix):
    # Each old generator has exactly one active and one radical option.
    options = {}
    for old in range(32):
        options[old] = [(new, int(matrix[new, old])) for new in range(32) if matrix[new, old]]
        assert len(options[old]) == 2
        assert sorted(new < 16 for new, _ in options[old]) == [False, True]
    result = defaultdict(int)
    for mask, coeff in source.items():
        old_indices = [i for i in range(32) if mask & (1 << i)]
        assert len(old_indices) == 10
        for radical_position in range(10):
            chosen = [next((new, value) for new, value in options[old]
                           if (new < 16) == (position == radical_position))
                      for position, old in enumerate(old_indices)]
            indices = [new for new, _ in chosen]
            if len(set(indices)) != 10:
                continue
            inversions = sum(indices[i] > indices[j]
                             for i in range(10) for j in range(i + 1, 10))
            sign = -1 if inversions & 1 else 1
            output = sum(1 << i for i in indices)
            value = coeff * sign
            for _, multiplier in chosen:
                value *= multiplier
            result[output] += value
    return {mask: value for mask, value in result.items() if value}


def cmul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def n0_ket(records, unit_input, rotor, join):
    inverse = basis_api.inverse_unit_state(unit_input, rotor)
    split_input = {(a, r): (-v if (a.bit_count() * r.bit_count()) & 1 else v)
                   for (a, r), v in inverse.items()}
    output = defaultdict(lambda: [Fraction(0), Fraction(0)])
    for (a, r), scalar in split_input.items():
        dual = a ^ 255
        sign = -1 if (a & 0xaa).bit_count() & 1 else 1
        for left, right, real, imag in records:
            y = join[right].get(dual)
            if y is None:
                continue
            value = cmul((real, imag), y)
            for active, z in join[left].items():
                term = cmul(value, z)
                cell = output[(active, r)]
                cell[0] += scalar * sign * term[0]
                cell[1] += scalar * sign * term[1]
    return {key: tuple(value) for key, value in output.items() if value != [0, 0]}


def det3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)


def main():
    gate, jets, n0, full, inventory = [json.loads(p.read_text())
                                      for p in (GATE, JETS, N0, FULL, INVENTORY)]
    assert all(x["passed"] for x in (gate, jets, n0, full, inventory))
    gamma_blob = pbw_api.GAMMA.read_bytes()
    gamma = np.frombuffer(gamma_blob, dtype="<i2", count=11 * 32 * 32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    identity = np.eye(32, dtype=np.int64)
    inverse_rotor = identity - gamma[0] @ (gamma[1] + gamma[6])
    forward_rotor = identity + gamma[0] @ (gamma[1] + gamma[6])
    assert np.array_equal(forward_rotor @ inverse_rotor, 2 * identity)

    pbw = pbw_api.load_pbw()
    inverse_pbw = {state: i for i, state in enumerate(pbw[0])}
    rotor = basis_api.load_h()
    _, join = join_api.read_join()
    prepared = []
    entries = []
    for item in jets["entries"]:
        name = item["name"]
        formal = read(P06 / f"actual-image-curvature-fourform-grade12-{name}-common-formal.bin",
                      b"P06F14I1")
        raw = one_radical_exterior(formal, inverse_rotor)
        assert all(value % 2 == 0 for value in raw.values())
        split = {mask: value // 2 for mask, value in raw.items()}
        saved = read(ROOT / item["split_payload"], b"P06H12J1")
        assert split == saved and len(split) == item["split_h1_support"]
        unit = block_transform(split, forward_rotor)
        assert all(mask.bit_count() == 10 for mask in unit)
        prepared.append(pbw_api.terms(sorted(unit.items())))
        entries.append({"name": name, "formal_terms": len(formal),
                        "split_h1_terms": len(split), "unit_terms": len(unit),
                        "split_sha256": sha(ROOT / item["split_payload"])})

    pairs = [(54817, 26898), (46241, 45673), (32389, 28566)]
    rows = []
    corrections = []
    controls = {}
    for item in n0["entries"]:
        basis_input = (61, 0) if item["sector"] == "84x128" else (39, 0)
        test = defaultdict(lambda: [Fraction(0), Fraction(0)])
        a, r = basis_input
        dual = a ^ 255
        sign = -1 if (a & 0xaa).bit_count() & 1 else 1
        for left, right, real, imag in item["typed_free_records"]:
            y = join[right].get(dual)
            if y is None:
                continue
            value = cmul((real, imag), y)
            for active, z in join[left].items():
                term = cmul(value, z)
                cell = test[(active, r)]
                cell[0] += sign * term[0]
                cell[1] += sign * term[1]
        controls[item["sector"]] = sum(value != [0, 0] for value in test.values())
        assert controls[item["sector"]] > 0
    for inp, out in pairs:
        target = []
        for source in prepared:
            after = defaultdict(int)
            for state, factor in fhat_api.right_charge_input(inp).items():
                for target_state, coeff in pbw_api.source_action(state, source).items():
                    after[target_state] += factor * coeff
            after = {state: value for state, value in after.items() if value}
            image, _ = fhat_api.left_f_after_t(after, pbw, inverse_pbw)
            target.append(image.get(out, 0))
        rows.append(target)
        ket_supports = []
        for item in n0["entries"]:
            ket = n0_ket(item["typed_free_records"], inp, rotor, join)
            ket_supports.append(len(ket))
            assert not ket
        corrections.append(ket_supports)
    assert rows == [row["q5_three_column_target"] for row in gate["target_rows"]]
    assert corrections == [[0, 0]] * 3
    determinant = det3(rows)
    assert determinant == gate["target_three_by_three_minor"]

    heights = Counter()
    for item in inventory["complete_irrep_rows"]:
        q, d, s = item["momentum_degree"], 32 - item["theta"], item["s_power"]
        candidates = [N + q - 1 + N - d // 2 for N in range(1, 17, 2)
                      if q - 1 + N - d // 2 >= 2 * s
                      and (q - 1 + N - d // 2) % 2 == 0]
        assert candidates
        heights[min(candidates)] += item["hom_multiplicity"]
    assert dict(heights) == {1: 3, 3: 6, 5: 7, 7: 6, 9: 7}
    projections = {}
    for branch in ("plus", "minus"):
        vectors = full["branches"][branch]["C_integer_kernel_basis"]
        assert len(vectors) == 26
        values = [vector[-3:] for vector in vectors]
        minors = [(indices, det3([values[i] for i in indices]))
                  for indices in itertools.combinations(range(26), 3)]
        first = next((indices, minor) for indices, minor in minors if minor)
        assert first[1] == 27000
        projections[branch] = {"basis_indices": list(first[0]), "minor": first[1]}

    report = {"schema": "p06-grade12-q5-h1-independent-audit-v1", "passed": True,
              "entries": entries, "target_rows": rows, "target_minor": determinant,
              "N0_two_sector_split_ket_supports": corrections,
              "N0_positive_split_basis_control_supports": controls,
              "height_multiplicities": dict(sorted(heights.items())),
              "C_kernel_q5_projection": projections,
              "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                               for path in (GATE, JETS, N0, FULL, INVENTORY,
                                            pbw_api.PBW, join_api.JOIN)},
              "scope": "Independent first h1 gate on common physical84 A': filtered exterior rotor, physical half-scale, right-Q then T then left-Fhat, ambient N0 zero kets, complete source heights and C-kernel projection. Necessary grade12 26-to-23 source reduction only; later heights, mixed grades, poles, image-only descent and off-shell conclusion remain open."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), rows, determinant)


if __name__ == "__main__":
    main()
