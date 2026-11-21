#!/usr/bin/env python3
"""Bind the exact rank-47 exclusion of the recorded grade-eight source model."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p06_grade8_h1_n0_type768_literal_independent_v1 import exact_rank

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade8-recorded47-strict-family-exclusion-binder-v1.json"
N2 = [836, 1733, 836, 1733]
N4 = [13286, 25932, 13286, 25932]
N6 = [57415, 110271, 57415, 110271]
N8 = [91345, 174762, 91345, 174762]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def determinant_mod(rows, prime):
    matrix = [[value.numerator * pow(value.denominator, -1, prime) % prime
               if isinstance(value, Fraction) else value % prime for value in row]
              for row in rows]
    assert len(matrix) == 47 and all(len(row) == 47 for row in matrix)
    determinant = 1
    for column in range(47):
        pivot = next((index for index in range(column, 47)
                      if matrix[index][column]), None)
        if pivot is None:
            return 0
        if pivot != column:
            matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
            determinant = -determinant
        value = matrix[column][column]
        determinant = determinant * value % prime
        inverse = pow(value, -1, prime)
        for index in range(column + 1, 47):
            if matrix[index][column]:
                factor = matrix[index][column] * inverse % prime
                for other in range(column + 1, 47):
                    matrix[index][other] = (matrix[index][other] -
                                            factor * matrix[column][other]) % prime
                matrix[index][column] = 0
    return determinant


def main():
    assert not OUT.exists()
    paths = []
    verified_inputs = {}

    def load(name):
        path = BASE / name
        paths.append(path)
        data = json.loads(path.read_text())
        assert data["passed"], name
        for relative, expected in data.get("input_sha256", {}).items():
            assert not Path(relative).is_absolute(), relative
            bound = ROOT / relative
            assert bound.resolve().is_relative_to(ROOT.resolve()), relative
            assert bound.is_file(), relative
            if relative not in verified_inputs:
                verified_inputs[relative] = sha(bound)
            assert verified_inputs[relative] == expected, (name, relative)
        return data

    def vector(name):
        data = load(name)
        assert data["source_channels_checked"] == 47
        row = [Fraction(0)] * 47
        for index, value in data["nonzero_source_values"]:
            row[index] = Fraction(value)
        return row

    manifest = load("actual-image-curvature-fourform-grade8-full47-source-manifest-v1.json")
    independent_manifest = load("actual-image-curvature-fourform-grade8-full47-source-manifest-independent-v1.json")
    assert manifest["complete_source_channels"] == independent_manifest["complete_channel_count"] == 47
    rank = load("actual-image-curvature-fourform-grade8-full47-allcharge-remote-rank-v1.json")
    prior = load("actual-image-curvature-fourform-grade8-h3-h5-row2-after44-necessary-binder-v1.json")
    forward = load("actual-image-curvature-fourform-grade8-h11-active-input0-forward-v1.json")
    terminal = vector("actual-image-curvature-fourform-grade8-h11-row0-2-full47-dual-v1.json")
    assert terminal[0] == 28385280 and sum(bool(value) for value in terminal) == 1
    forward_row = [Fraction(0)] * 47
    for item in forward["rows"]:
        forward_row[item["source_index"]] = Fraction(
            dict(item["full_output_numerator"]).get(2, 0), item["denominator"])
    assert forward_row == terminal

    n0 = load("actual-image-curvature-fourform-grade8-h7-row0-2-n0-type768-screen-v1.json")
    assert n0["literal_row"] == [0, 2] and n0["N0_relevant_type768_zero"]
    assert n0["N0_type768_complex_columns_checked"] == 24
    n2 = load("actual-image-curvature-fourform-grade8-h7-row0-2-n2-independent-v1.json")
    assert [x["raw_target_weight_columns"] for x in n2["entries"]] == N2
    assert all(x["all_rows_zero"] for x in n2["entries"])
    assert all(x["unit_input_output"] == [0, 2] for x in n2["entries"])
    n4 = load("actual-image-curvature-fourform-grade8-h7-input0-output2-n4-indexed-v1.json")
    n4_ind = load("actual-image-curvature-fourform-grade8-h7-input0-output2-n4-independent-v1.json")
    assert n4["literal_row"] == [0, 2] and n4["full_raw_target_weight_basis_zero"]
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in n4["entries"] if "sector" in x] == N4
    assert [x["raw_target_weight_columns"] for x in n4_ind["entries"]] == N4
    assert all(x["all_rows_zero"] and x["unit_input_output"] == [0, 2]
               for x in n4_ind["entries"])
    n6 = load("actual-image-curvature-fourform-grade8-h7-row0-2-n6-full-weight-screen-v1.json")
    n6_ind = load("actual-image-curvature-fourform-grade8-h7-row0-2-n6-independent-v1.json")
    assert n6["row"] == [0, 2] and n6["full_raw_target_weight_basis_zero"]
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in n6["entries"]] == N6
    assert [x["raw_target_weight_columns"] for x in n6_ind["entries"]] == N6
    assert all(x["all_rows_zero"] and x["unit_input_output"] == [0, 2]
               for x in n6_ind["entries"])
    n8 = load("actual-image-curvature-fourform-grade8-h9-row0-2-n8-bounded-200000-v1.json")
    n8_ind = load("actual-image-curvature-fourform-grade8-h9-row0-2-n8-chevalley-200000-v1.json")
    assert n8["row"] == n8_ind["row"] == [0, 2]
    assert n8["all_scanned_columns_zero"] and n8_ind["complete_raw_target_weight_zero"]
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in n8["entries"]] == N8
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in n8_ind["entries"]] == N8
    n10 = load("actual-image-curvature-fourform-grade8-h11-row0-2-n10-bounded-120000-v1.json")
    n10_ind = load("actual-image-curvature-fourform-grade8-h11-row0-2-n10-symmetric-120000-v1.json")
    assert n10["row"] == n10_ind["row"] == [0, 2]
    assert n10["all_scanned_columns_zero"] and n10_ind["complete_raw_target_weight_zero"]
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in n10["entries"]] == N6
    assert [x["target_weight_columns_scanned_until_first_hit"] for x in n10_ind["entries"]] == N6

    h1 = [vector("actual-image-curvature-fourform-grade8-h1-row0-36851-full47-dual-probe-v1.json")]
    h1.extend(vector(f"actual-image-curvature-fourform-grade8-h1-row0-{output}-full47-dual-v1.json")
              for output in (2, 32771))
    h3 = []
    for output in (296, 872, 920, 10646, 38507):
        suffix = "dual" if output == 296 else "linear-dual"
        h3.append(vector(f"actual-image-curvature-fourform-grade8-h3-row0-{output}-full47-{suffix}-probe-v1.json"))
    for index in range(1, 4):
        h3.append(vector(f"actual-image-curvature-fourform-grade8-h3-circuit{index}-full47-linear-dual-probe-v1.json"))
    h3.append(vector("actual-image-curvature-fourform-grade8-h3-row0-2-full47-dual-v1.json"))
    h5 = []
    for output in (296, 872, 10646, 386, 32771):
        suffix = "dual" if output == 296 else "linear-dual"
        h5.append(vector(f"actual-image-curvature-fourform-grade8-h5-row0-{output}-full47-{suffix}-probe-v1.json"))
    for index in range(1, 8):
        h5.append(vector(f"actual-image-curvature-fourform-grade8-h5-circuit{index}-full47-linear-dual-probe-v1.json"))
    h5.append(vector("actual-image-curvature-fourform-grade8-h5-row0-2-full47-dual-v1.json"))
    h7 = [vector(f"actual-image-curvature-fourform-grade8-h7-row0-{output}-full47-dual-probe-h7-v1.json")
          for output in (296, 872, 10646, 386, 32771, 920, 38507, 2, 2450, 962, 2465)]
    circuits = [vector(f"actual-image-curvature-fourform-grade8-h7-circuit{index}-full47-linear-dual-probe-h7-v1.json")
                for index in range(1, 4)]
    four = [vector(f"actual-image-curvature-fourform-grade8-h7-row{state}-{output}-full47-dual-v1.json")
            for state, output in ((2, 298), (54817, 10512), (54817, 11088), (54817, 13890))]
    branches = {}
    determinant_witnesses = {}
    for branch in ("plus", "minus"):
        C = [item["row"] for item in rank["branches"][branch]["C_witnesses"]]
        rows = C + h1 + h3 + h5 + h7 + circuits + four
        assert exact_rank(rows) == prior["ranks_by_branch"][branch][-1] == 46
        rows.append(terminal)
        assert exact_rank(rows) == 47
        branches[branch] = [46, 47]
        determinant_witnesses[branch] = {
            str(prime): determinant_mod(rows, prime)
            for prime in (1000000007, 1000000009)
        }
        assert all(determinant_witnesses[branch].values())
    result = {
        "schema": "p06-grade8-recorded47-strict-family-exclusion-binder-v1",
        "passed": True,
        "finite_model_nonzero_coefficient_kernel_excluded": True,
        "recorded_source_channels": 47,
        "ranks_by_branch": branches,
        "determinant_mod_prime": determinant_witnesses,
        "terminal_row": [11, 0, 2],
        "terminal_source_response": [[0, "28385280"]],
        "verified_direct_input_files": len(verified_inputs),
        "terminal_correction_coverage": {
            "N0_relevant_complex_columns": 24,
            "N2_raw_columns": sum(N2),
            "N4_raw_columns_each_implementation": sum(N4),
            "N6_raw_columns_each_implementation": sum(N6),
            "N8_raw_columns_each_implementation": sum(N8),
            "N10_raw_columns_each_implementation": sum(N6),
        },
        "height_transfer": "For fixed unit Fock row 0 to 2, each raw ambient N-grade functional is defined by the same U_phys, right Morita pairing and radial wedge action, independent of which source radical height invokes it. The h11 gate therefore reuses complete lower-N receipts from the identical row and adds full N8 and N10 receipts.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
        "scope": "Exact rank-47 finite-matrix exclusion of nonzero coefficients in the recorded 47-channel homogeneous strict regular-G4 grade-eight source model, at the normalized nonnull momentum and both sign branches. This does not establish that the recorded model exhausts every conceivable parent construction, nor prove off-shell supergravity or irreducibility.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), branches, flush=True)


if __name__ == "__main__":
    main()
