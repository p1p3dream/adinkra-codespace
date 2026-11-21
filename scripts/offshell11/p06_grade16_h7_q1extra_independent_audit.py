#!/usr/bin/env python3
"""Independent sparse rotor and direct-word audit of grade16 q1-extra h7 rows."""
from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
SPLIT = P06 / "actual-image-curvature-fourform-grade16-q1-00100-copy1-common-h7-split.bin"
PRIMARY = P06 / "actual-image-curvature-fourform-grade16-h7-two-line-target-preflight.json"
FULL = P06 / "actual-image-curvature-fourform-grade16-full13-stream-rank.json"
H5 = P06 / "actual-image-curvature-fourform-grade16-h5-complete-ambient-three-row-rank.json"
GEOMETRIC = P06 / "actual-image-curvature-fourform-grade16-h7-geometric-target-preflight.json"
OUT = P06 / "actual-image-curvature-fourform-grade16-h7-q1extra-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_split() -> dict[int, int]:
    blob = SPLIT.read_bytes()
    assert blob[:8] == b"P06H16J1"
    count = struct.unpack_from("<I", blob, 8)[0]
    assert count == 275808 and len(blob) == 12 + count * 12
    return dict(struct.unpack_from("<Iq", blob, 12 + 12 * i)
                for i in range(count))


def rotor_blocks(source: dict[int, int], matrix: np.ndarray) -> dict[int, int]:
    """Separate direct 2×2 exterior expansion, no producer rotor call."""
    assert {mask.bit_count() for mask in source} == {14}
    for bit in range(16):
        low, high = 1 << bit, 1 << (bit + 16)
        below_high_above_low = ((1 << (bit + 16)) - 1) & ~((1 << (bit + 1)) - 1)
        low_to_high = int(matrix[bit + 16, bit])
        high_to_low = int(matrix[bit, bit + 16])
        assert low_to_high in (-1, 1) and high_to_low == -low_to_high
        next_source = defaultdict(int)
        for mask, coefficient in source.items():
            occupancy = bool(mask & low) + bool(mask & high)
            if occupancy == 2:
                next_source[mask] += 2 * coefficient
            else:
                next_source[mask] += coefficient
                if occupancy == 1:
                    crossing = -1 if (mask & below_high_above_low).bit_count() & 1 else 1
                    next_source[mask ^ low ^ high] += (
                        low_to_high if mask & low else high_to_low) * crossing * coefficient
        source = {mask: coefficient for mask, coefficient in next_source.items() if coefficient}
    return source


def right_charge(state: int) -> dict[int, int]:
    out = defaultdict(int)
    for generator, sign in ((0, 1), (16, -1)):
        coefficient, target = fock.generator_action(generator, state)
        if coefficient:
            out[target] += sign * coefficient
    return {target: coefficient for target, coefficient in out.items() if coefficient}


def direct_target(unit: dict[int, int], input_state: int,
                  row: dict[int, int]) -> tuple[int, int, int]:
    # Apply graded-right charge first, then every exterior source monomial,
    # finally the archived exact left Fhat row. No producer prepared-word ABI.
    after = defaultdict(int)
    checks = 0
    for start, right_coefficient in right_charge(input_state).items():
        for mask, source_coefficient in unit.items():
            coefficient, target = fock.direct_term_action(mask, start)
            checks += 1
            if coefficient:
                after[target] += right_coefficient * source_coefficient * coefficient
    return sum(coefficient * after[state] for state, coefficient in row.items()), checks, sum(bool(x) for x in after.values())


def determinant2(rows: list[list[int]]) -> int:
    return rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]


def main() -> None:
    primary = json.loads(PRIMARY.read_text())
    full = json.loads(FULL.read_text())
    h5 = json.loads(H5.read_text())
    geometric = json.loads(GEOMETRIC.read_text())
    assert primary["passed"] and full["passed"] and h5["passed"] and geometric["passed"]
    source = read_split()
    gamma = np.frombuffer(fock.GAMMA.read_bytes(), dtype="<i2", count=11*32*32,
                          offset=72).astype(np.int64).reshape(11, 32, 32)
    forward = np.eye(32, dtype=np.int64) + gamma[0] @ (gamma[1] + gamma[6])
    unit = rotor_blocks(source, forward)
    assert len(source) == len(unit) == 275808
    assert unit[1268029152] == -3194880
    row_functionals = {
        26898: {26898: 660, 38433: -660},
        5739: {5739: 660, 10647: 660},
    }
    selected = ((54817, 26898), (27031, 5739))
    direct = {}
    for input_state, output_state in selected:
        value, checks, after_support = direct_target(
            unit, input_state, row_functionals[output_state])
        expected = dict(primary["q1extra_rows"][str(input_state)]["F_T_right_r"])[output_state]
        assert value == expected
        direct[str(input_state)] = {
            "output": output_state, "exact_target": value,
            "direct_exterior_word_checks": checks, "after_T_support": after_support,
            "factor_to_common_scale_32768": 2,
            "common_scale_target": 2 * value,
        }
    assert direct["54817"]["exact_target"] == -1162661068800
    assert direct["27031"]["exact_target"] == -6394635878400
    combined = {}
    for branch in ("plus", "minus"):
        basis = full["branch_results"][branch]["integer_kernel_basis"]
        residual = primary["residual_by_branch"][branch]
        vectors = residual["source_vectors_in_13_columns"]
        derived = [[sum(coefficient * basis[j][column]
                        for j, coefficient in enumerate(line))
                    for column in range(13)]
                   for line in h5["branch_results"][branch]["kernel_basis_in_K0_to_K4"]]
        assert vectors == derived
        for vector in vectors:
            assert all(vector[column] == 0 for column in (1, 3, 5, 8, 9, 10, 11, 12))
        rows = []
        for input_state, output_state in selected:
            geometric_values = [dict(entry["rows"][str(input_state)]["F_T_right_r"]).get(output_state, 0)
                                * entry["factor_to_common_integer_scale_32768"]
                                for entry in geometric["entries"]]
            extra_value = direct[str(input_state)]["common_scale_target"]
            rows.append([sum(vector[column] * value
                             for column, value in zip((0, 2, 4, 6), geometric_values))
                         + vector[7] * extra_value for vector in vectors])
        assert rows == [row["residual_V1_V2_target"] for row in residual["target_rows"][:2]]
        combined[branch] = {"matrix": rows, "determinant": determinant2(rows)}
    assert combined["plus"]["determinant"] == 7029809299570744809599533056000
    assert combined["minus"]["determinant"] == 6699623002957665229848182784000
    receipt = {
        "schema": "p06-grade16-h7-q1extra-independent-audit-v1",
        "passed": True,
        "primary_sha256": sha(PRIMARY),
        "split_payload_sha256": sha(SPLIT),
        "split_and_unit_terms": 275808,
        "selected_direct_rows": direct,
        "branch_residual_two_row_matrices": combined,
        "scope": "Separate 2×2 exterior rotor and direct per-monomial Fhat*T*graded-right-charge replay on two q1-extra h7 rows. Geometric target rows are taken from the separately sealed preflight; exact common-scale factor2 and residual 2×2 determinants are replayed. Ambient h6 correction and selector conclusion remain open.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (SPLIT, PRIMARY, FULL, H5, GEOMETRIC, fock.GAMMA, fock.PBW)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), combined)


if __name__ == "__main__":
    main()
