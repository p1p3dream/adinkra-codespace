#!/usr/bin/env python3
"""Exact D5 character dimensions of the coupled unit-momentum 120 block."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import p06_grade24_h3_f1_probe as fock_ops

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_block_v1.json"
FILTER = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_fhat_unit_filter_audit_v1.json"
CHARGE = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_unit_charge_preflight_v1.json"
ZERO = (0, 0, 0, 0, 0)
RHO2 = (8, 6, 4, 2, 0)
THREEFORM2 = (2, 2, 2, 0, 0)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(a: tuple[int, ...], b: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(x + y for x, y in zip(a, b))


def tensor(left: Counter, right: Counter) -> Counter:
    result = Counter()
    for a, ma in left.items():
        for b, mb in right.items():
            result[add(a, b)] += ma * mb
    return result


def exterior(weights: list[tuple[int, ...]], degree: int) -> Counter:
    result = Counter()
    for choice in itertools.combinations(weights, degree):
        result[tuple(sum(w[i] for w in choice) for i in range(5))] += 1
    return result


def fock_actual() -> Counter:
    # The saved minimal-Clifford weight formula is
    # (popcount(mask)-8, sum selected four-sign weights).
    character = Counter({(-8, 0, 0, 0, 0): 1})
    for bit in range(16):
        weight = (1,) + tuple(
            1 if ((bit >> (3 - axis)) & 1) == 0 else -1
            for axis in range(4)
        )
        for existing, count in list(character.items()):
            character[add(existing, weight)] += count
    assert sum(character.values()) == 65536
    return character


def fock_by_charge() -> dict[int, Counter]:
    weights = [
        (1,) + tuple(
            1 if ((bit >> (3 - axis)) & 1) == 0 else -1
            for axis in range(4)
        )
        for bit in range(16)
    ]
    state_weights = [ZERO] * (1 << 16)
    state_weights[0] = (-8, 0, 0, 0, 0)
    by_charge: dict[int, Counter] = {}
    for mask in range(1 << 16):
        if mask:
            low = mask & -mask
            state_weights[mask] = add(
                state_weights[mask ^ low], weights[low.bit_length() - 1]
            )
        q = fock_ops.charge(mask)
        by_charge.setdefault(q, Counter())[state_weights[mask]] += 1
    return by_charge


def weyl_multiplicity(character: Counter, highest2: tuple[int, ...]) -> int:
    result = 0
    for permutation in itertools.permutations(range(5)):
        inversions = sum(
            permutation[i] > permutation[j]
            for i in range(5) for j in range(i + 1, 5)
        )
        sign = -1 if inversions & 1 else 1
        for flips in itertools.product((-1, 1), repeat=5):
            if flips.count(-1) & 1:
                continue  # D5 Weyl group has even sign changes.
            query = tuple(
                highest2[i] + RHO2[i] - flips[i] * RHO2[permutation[i]]
                for i in range(5)
            )
            result += sign * character.get(query, 0)
    return result


def multiplicity_in_tensor(external: Counter, fock: Counter) -> int:
    # Avoid materializing the 20-million-dimensional tensor character.
    total = 0
    for permutation in itertools.permutations(range(5)):
        inversions = sum(
            permutation[i] > permutation[j]
            for i in range(5) for j in range(i + 1, 5)
        )
        sign = -1 if inversions & 1 else 1
        for flips in itertools.product((-1, 1), repeat=5):
            if flips.count(-1) & 1:
                continue
            query = tuple(
                THREEFORM2[i] + RHO2[i] - flips[i] * RHO2[permutation[i]]
                for i in range(5)
            )
            total += sign * sum(
                count * fock.get(tuple(query[i] - weight[i] for i in range(5)), 0)
                for weight, count in external.items()
            )
    return total


def main() -> None:
    assert not OUT.exists()
    filtered = json.loads(FILTER.read_text())
    charge = json.loads(CHARGE.read_text())
    assert filtered["passed"] and charge["passed"]
    assert filtered["certified_charge_six_rank"] == 120
    fock = fock_actual()
    spinor_plus_weights = [
        tuple(signs)
        for signs in itertools.product((-1, 1), repeat=5)
        if sum(s < 0 for s in signs) % 2 == 0
    ]
    # An independently constructed exterior character matches every weight.
    independently = Counter({ZERO: 1})
    for weight in spinor_plus_weights:
        for existing, count in list(independently.items()):
            independently[add(existing, weight)] += count
    assert independently == fock
    charged = fock_by_charge()
    recovered = Counter()
    for character in charged.values():
        recovered.update(character)
    assert recovered == fock
    assert Counter({add(weight, (1, 0, 0, 0, 0)): count
                    for weight, count in fock.items()}) != independently
    vector_weights = [
        tuple(2 * sign if axis == j else 0 for axis in range(5))
        for j in range(5) for sign in (-1, 1)
    ]
    vector10 = Counter(vector_weights)
    form3 = exterior(vector_weights, 3)
    form4 = exterior(vector_weights, 4)
    spinor32 = Counter(itertools.product((-1, 1), repeat=5))
    assert [sum(x.values()) for x in (vector10, form3, form4, spinor32)] == [
        10, 120, 210, 32
    ]
    assert weyl_multiplicity(Counter({ZERO: 1}), THREEFORM2) == 0
    assert weyl_multiplicity(vector10, THREEFORM2) == 0
    assert weyl_multiplicity(form3, THREEFORM2) == 1
    pieces = {
        "longitudinal_vector_1": Counter({ZERO: 1}),
        "transverse_vector_10": vector10,
        "longitudinal_fourform_120": form3,
        "transverse_fourform_210": form4,
    }
    source = {
        name: multiplicity_in_tensor(character, fock)
        for name, character in pieces.items()
    }
    for name, character in pieces.items():
        assert weyl_multiplicity(tensor(character, fock), THREEFORM2) == source[name]
    assert source == {
        "longitudinal_vector_1": 2,
        "transverse_vector_10": 0,
        "longitudinal_fourform_120": 7,
        "transverse_fourform_210": 6,
    }
    # W320 restricted to Spin10 is V10 tensor S32:
    # (1+V10) tensor S32 minus gamma-trace S32.
    target = multiplicity_in_tensor(tensor(vector10, spinor32), fock)
    assert target == 14
    assert weyl_multiplicity(
        tensor(tensor(vector10, spinor32), fock), THREEFORM2
    ) == target
    assert weyl_multiplicity(fock, THREEFORM2) == 2
    charged_source = {
        name: {
            str(q): multiplicity_in_tensor(character, charged[q])
            for q in sorted(charged)
        }
        for name, character in pieces.items()
    }
    charged_target = {
        str(q): multiplicity_in_tensor(tensor(vector10, spinor32), charged[q])
        for q in sorted(charged)
    }
    charged_source = {
        name: {q: count for q, count in rows.items() if count}
        for name, rows in charged_source.items()
    }
    charged_target = {q: count for q, count in charged_target.items() if count}
    assert charged_source == {
        "longitudinal_vector_1": {"-6": 1, "6": 1},
        "transverse_vector_10": {},
        "longitudinal_fourform_120": {
            "-8": 1, "-4": 2, "0": 1, "4": 2, "8": 1
        },
        "transverse_fourform_210": {
            "-6": 2, "-2": 1, "2": 1, "6": 2
        },
    }
    assert charged_target == {
        "-7": 2, "-5": 3, "-3": 1, "-1": 1,
        "1": 1, "3": 1, "5": 3, "7": 2
    }
    assert all(
        sum(rows.values()) == source[name]
        for name, rows in charged_source.items()
    )
    assert sum(charged_target.values()) == target
    report = {
        "schema": "coupled-vector-320-spin10-120-block-v1",
        "passed": True,
        "momentum": "p=e0, p^2=1",
        "group": "complex Spin(10), D5",
        "minimal_fock_dimension": 65536,
        "fock_weight_count": len(fock),
        "actual_fock_character_equals_independent_exterior_spinor_character": True,
        "full_tensor_convolution_replays": 5,
        "D5_Weyl_terms": 1920,
        "fock_120_multiplicity": 2,
        "source_120_multiplicity_by_external_piece": source,
        "source_120_multiplicity_by_external_piece_and_charge": charged_source,
        "total_source_120_multiplicity": sum(source.values()),
        "target_W320_120_multiplicity": target,
        "target_W320_120_multiplicity_by_charge": charged_target,
        "filtered_scalar_image_120_multiplicity": 1,
        "possible_direct_scalar_readout_source_channels": 10,
        "coupled_constraint_reduced_matrix_shape": [target, sum(source.values())],
        "scalar_image_reduced_row_shape": [1, sum(source.values())],
        "vacuum_weight_mutation_detected": True,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (FILTER, CHARGE, Path(fock_ops.__file__), Path(__file__))
        },
        "boundary": "Exact character multiplicities and matrix sizes only. No Clebsch columns, coupled-kernel rank, scalar-image rank increment, null-DVR lattice, gauge resolution, or off-shell result.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({
        "receipt": str(OUT.relative_to(ROOT)),
        "sha256": sha(OUT),
        "source_multiplicity": sum(source.values()),
        "target_multiplicity": target,
        "source_pieces": source,
    }))


if __name__ == "__main__":
    main()
