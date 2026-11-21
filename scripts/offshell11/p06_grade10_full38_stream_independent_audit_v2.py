#!/usr/bin/env python3
"""Independent sparse all-row exact-rank audit of the full38 GPU source join."""

import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from p06_grade16_geometric_independent_audit import parse, rank_mod


ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
RUN = P06 / "curvature-fourform-grade10-full38-stream-v1"
PRIMARY = P06 / "actual-image-curvature-fourform-grade10-full38-stream-rank.json"
SOURCE = P06 / "actual-image-curvature-fourform-grade10-full38-source-manifest.json"
GPU = P06 / "actual-image-curvature-fourform-grade10-full38-gpu-run-manifest-v2.json"
OUT = P06 / "actual-image-curvature-fourform-grade10-full38-stream-independent-audit-v2.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def integer_nullspace(rows, width):
    a = [[Fraction(x) for x in row] for row in rows]
    pivots = []
    for col in range(width):
        pivot = next((i for i in range(len(pivots), len(a)) if a[i][col]), None)
        if pivot is None:
            continue
        r = len(pivots)
        a[r], a[pivot] = a[pivot], a[r]
        z = a[r][col]
        a[r] = [x / z for x in a[r]]
        for i in range(len(a)):
            if i != r and a[i][col]:
                z = a[i][col]
                a[i] = [x - z * y for x, y in zip(a[i], a[r])]
        pivots.append(col)
    free = [i for i in range(width) if i not in pivots]
    basis = []
    for col in free:
        vector = [Fraction(0)] * width
        vector[col] = 1
        for r, pivot in enumerate(pivots):
            vector[pivot] = -a[r][col]
        denominator = math.lcm(*(x.denominator for x in vector))
        values = [int(x * denominator) for x in vector]
        divisor = math.gcd(*values)
        basis.append([x // divisor for x in values])
    return basis, pivots


def all_rows(columns, channels):
    for channel in channels:
        keys = set().union(*(column[channel] for column in columns))
        for cell in keys:
            yield channel, cell, [column[channel].get(cell, 0) for column in columns]


def main():
    primary, source, gpu = [json.loads(path.read_text()) for path in
                            (PRIMARY, SOURCE, GPU)]
    assert all(item["passed"] for item in (primary, source, gpu))
    assert primary["typed_columns"] == len(source["ordered_columns"]) == 38
    assert primary["complete_strict_regular_source_family"]
    assert primary["ordered_columns"] == [row["name"] for row in source["ordered_columns"]]
    assert sha(SOURCE) == primary["input_sha256"][str(SOURCE.relative_to(ROOT))]
    assert sha(GPU) == primary["input_sha256"][str(GPU.relative_to(ROOT))]
    assert [row["payload_sha256"] for row in gpu["ordered_columns"]] == [
        row["payload_sha256"] for row in source["ordered_columns"]]
    columns = []
    mode_checks = 0
    for row in gpu["ordered_columns"]:
        index, degree, name = row["index"], row["formal_degree"], row["name"]
        stem = f"column{index:02d}"
        normal = RUN / f"{stem}-normal.bin"
        report = RUN / f"{stem}-normal.json"
        report_data = json.loads(report.read_text())
        assert report_data["passed"] and report_data["source_grade"] == degree
        assert report_data["matrix_cells"] == report_data["matrix_checks"] == 1639960
        assert sha(normal) == primary["four_mode_mutation"][name]["normal_sha256"]
        columns.append(parse(normal, degree))
        for mode in ("replay", "memcheck", "synccheck"):
            binary = RUN / f"{stem}-{mode}.bin"
            alternate_report = RUN / f"{stem}-{mode}.json"
            assert sha(binary) == sha(normal)
            assert sha(binary) == primary["four_mode_mutation"][name]["other_mode_sha256"][mode]
            assert sha(alternate_report) == sha(report)
            if mode != "replay":
                assert (RUN / f"{stem}-{mode}.log").read_text().strip().endswith(
                    "ERROR SUMMARY: 0 errors")
            mode_checks += 1
        assert sha(RUN / f"{stem}-mutation.bin") != sha(normal)
        assert sha(RUN / f"{stem}-mutation.bin") == primary["four_mode_mutation"][name]["mutation_sha256"]
        assert sha(ROOT / row["mutant"]) == row["mutant_sha256"]
        assert json.loads((RUN / f"{stem}-mutation.json").read_text())["passed"]
    assert len(columns) == 38 and mode_checks == 114
    branches = {}
    for branch, op in (("plus", 1), ("minus", 2)):
        saved = primary["branches"][branch]
        c_rank = saved["C_rank"]
        c_kernel = saved["C_integer_kernel_basis"]
        assert len(c_kernel) == 38 - c_rank and rank_mod(c_kernel) == len(c_kernel)
        c_witness = [row["row"] for row in saved["C_witnesses"]]
        assert len(c_witness) == c_rank and rank_mod(c_witness) == c_rank
        for witness in saved["C_witnesses"]:
            assert witness["operator"] in (op, 3)
            assert witness["row"] == [column[witness["operator"]].get(witness["cell"], 0)
                                      for column in columns]
        c_count = 0
        for _, _, row in all_rows(columns, (op, 3)):
            assert all(sum(x * y for x, y in zip(row, vector)) == 0
                       for vector in c_kernel)
            c_count += 1
        assert c_count == saved["C_rows_checked"]
        joint_rank = saved["C_plus_Fhat_rank"]
        joint_witness = c_witness + [row["row"] for row in saved["image_witnesses"]]
        for witness in saved["image_witnesses"]:
            assert witness["operator"] == 0
            assert witness["row"] == [column[0].get(witness["cell"], 0)
                                      for column in columns]
        assert len(joint_witness) == joint_rank
        assert rank_mod(joint_witness) == joint_rank
        joint_kernel, pivots = integer_nullspace(joint_witness, 38)
        assert len(pivots) == joint_rank and len(joint_kernel) == 38 - joint_rank
        joint_count = 0
        for _, _, row in all_rows(columns, (op, 3, 0)):
            assert all(sum(x * y for x, y in zip(row, vector)) == 0
                       for vector in joint_kernel)
            joint_count += 1
        assert joint_count == saved["joint_rows_checked"]
        assert saved["constrained_longitudinal120_image_rank"] == joint_rank - c_rank
        branches[branch] = {
            "C_exact_rank": c_rank, "C_kernel_dimension": len(c_kernel),
            "C_rows_checked": c_count, "joint_exact_rank": joint_rank,
            "joint_kernel_dimension": len(joint_kernel),
            "joint_rows_checked": joint_count,
            "nonnull_longitudinal120_image_rank": joint_rank - c_rank,
        }
        print(branch, branches[branch], flush=True)
    result = {
        "schema": "p06-grade10-full38-stream-independent-audit-v2",
        "passed": True,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, SOURCE, GPU)},
        "columns": 38,
        "four_mode_identity_checks": mode_checks,
        "branches": branches,
        "scope": "Independent complete38 sparse GPU binary parse, four-mode/mutation bindings, exact characteristic-zero C and joint ranks from full-row kernel annihilation plus witness lower bounds. Normalized nonnull p=z source-level longitudinal120 only; null selector, image-only descent, mixed grades, poles and off-shell existence open.",
    }
    assert not OUT.exists(), f"Refusing to overwrite {OUT}"
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), flush=True)


if __name__ == "__main__":
    main()
