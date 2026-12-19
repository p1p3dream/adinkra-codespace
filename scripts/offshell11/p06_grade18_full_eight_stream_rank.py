#!/usr/bin/env python3
"""Exact eight-channel grade18 regular-G4 constrained source/image join."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import all_rows, exact_rank, nullspace, sparse

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
GEOM = BASE / "curvature-fourform-grade18-geometric-stream-v1"
HOOK = BASE / "curvature-fourform-grade18-hooks-stream-v1"
MANIFEST = BASE / "actual-image-curvature-fourform-grade18-regular-manifest.json"
SEEDS = BASE / "actual-image-curvature-fourform-grade18-hook-highest-seeds.json"
Q3 = BASE / "actual-image-curvature-fourform-grade18-q3-20100-cyclic-gpu.json"
Q4 = BASE / "actual-image-curvature-fourform-grade18-q4-theta26-20010-cyclic-gpu.json"
Q3AUDIT = BASE / "actual-image-curvature-fourform-grade18-q3-20100-cyclic-independent-audit.json"
Q4AUDIT = BASE / "actual-image-curvature-fourform-grade18-q4-cyclic-independent-audit.json"
GEOMAUDIT = BASE / "actual-image-curvature-fourform-grade18-stream-independent-audit.json"
Q3REGULAR = BASE / "actual-image-curvature-fourform-grade18-q3-regular-clebsch.json"
Q4FIELD = BASE / "actual-image-curvature-fourform-grade18-q4-field-replay.json"
HOOKFIELD = BASE / "actual-image-curvature-fourform-grade18-hook-regular-field-independent-audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and manifest["complete_regular_descendant_count"] == 8
    assert json.loads(SEEDS.read_text())["passed"]
    for path in (Q3, Q4, Q3AUDIT, Q4AUDIT, GEOMAUDIT, Q3REGULAR, Q4FIELD, HOOKFIELD):
        assert json.loads(path.read_text())["passed"]
    assert json.loads(Q4FIELD.read_text())["invariant_pairing"] == "21"
    assert json.loads(HOOKFIELD.read_text())["q3_20100"]["opposite_invariant_pairing"] == "9"
    geometric = manifest["available_geometric_columns"]
    entries = [(GEOM, e["name"], e["formal_degree"]) for e in geometric]
    entries += [(HOOK, "q3-20100", 8), (HOOK, "q4-20010", 6)]
    columns = []
    seals = {}
    for folder, name, grade in entries:
        primary = folder / f"{name}.bin"
        report = json.loads((folder / f"{name}.json").read_text())
        assert report["passed"] and report["matrix_cells"] == report["matrix_checks"] == 1639960
        assert report["source_grade"] == grade
        columns.append(sparse(primary, grade))
        for mode in ("replay", "memcheck", "synccheck"):
            assert sha(folder / f"{name}-{mode}.bin") == sha(primary)
            assert sha(folder / f"{name}-{mode}.json") == sha(folder / f"{name}.json")
            if mode in ("memcheck", "synccheck"):
                assert (folder / f"{name}-{mode}.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
        assert sha(folder / f"{name}-mutation.bin") != sha(primary)
        seals[name] = {"primary_sha256": sha(primary), "normal_report_sha256": sha(folder / f"{name}.json"),
                       "mutation_sha256": sha(folder / f"{name}-mutation.bin"),
                       "image_nonzero": report["image_nonzero"],
                       "membership_nonzero": report["membership_nonzero"]}
    results = {}
    for branch, operator in (("plus", 1), ("minus", 2)):
        rank, witness, row_count = exact_rank(columns, (operator, 3))
        kernel = nullspace([w["row"] for w in witness], 8)
        assert rank == 3 and len(kernel) == 5
        assert all(sum(row[i] * vector[i] for i in range(8)) == 0
                   for _, _, row in all_rows(columns, (operator, 3)) for vector in kernel)
        full_rank, full_witness, full_rows = exact_rank(columns, (operator, 3, 0))
        assert full_rank == 6 and full_rank - rank == 3
        full_kernel = nullspace([w["row"] for w in full_witness], 8)
        assert len(full_kernel) == 2
        assert all(sum(row[i] * vector[i] for i in range(8)) == 0
                   for _, _, row in all_rows(columns, (operator, 3, 0)) for vector in full_kernel)
        image_rows = [77186, 84200, 892950]
        image_matrix = [[sum(kernel[k][i] * columns[i][0].get(cell, 0) for i in range(8))
                         for k in (0, 3, 4)] for cell in image_rows]
        a = image_matrix
        determinant = (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
                       - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                       + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
        assert determinant == 2980395207015316586496000
        results[branch] = {
            "source_constraint_rank": rank, "source_constraint_nullity": 5,
            "constraint_all_rows_checked": row_count, "constraint_witnesses": witness,
            "integer_kernel_basis": kernel,
            "constraint_plus_image_rank": full_rank,
            "image_rank_on_constrained_kernel": 3,
            "constraint_plus_image_all_rows_checked": full_rows,
            "extra_image_witnesses": full_witness[rank:],
            "source_and_image_joint_kernel_basis": full_kernel,
            "three_image_minor_rows": image_rows,
            "three_image_minor_columns": [0, 3, 4],
            "three_image_minor_matrix": image_matrix,
            "three_image_minor": determinant,
        }
    assert results["plus"]["integer_kernel_basis"] == results["minus"]["integer_kernel_basis"]
    receipt = {
        "schema": "p06-grade18-full-eight-stream-rank-v2", "passed": True,
        "raw_gpu_row_arithmetic_passed": True,
        "ordered_columns": [e[1] for e in entries], "source_channels_complete": True,
        "valid_regular_g4_inference": True,
        "valid_regular_source_inference": True,
        "hook_Hom_scales_free": True,
        "supersession": "The v1 eight-row receipt was rejected because q4 had been tested in Sym²V tensor Lambda4V. The corrected q4 H³V tensor Lambda3V physical pairing is independently replayed and nonzero; this restores the same target-side GPU row subspace up to a nonzero column scaling.",
        "longitudinal_parameter": manifest["longitudinal_field_input"],
        "common_null_parameter_guard": manifest["regression_guard"],
        "seals": seals, "branches": results,
        "input_sha256": {str(p.relative_to(ROOT)): sha(p)
                         for p in (MANIFEST, SEEDS, Q3, Q4, Q3AUDIT, Q4AUDIT, GEOMAUDIT,
                                   Q3REGULAR, Q4FIELD, HOOKFIELD)},
        "scope": "Complete eight-channel grade18 strict regular-G4 source C_sigma screen at p=z longitudinal120. Exact all-row rank and image rank are invariant under free nonzero hook Hom scales. Spin10 covariance and nonnull density give global polynomial source identities. Null selector, intrinsic unit, and image-only descent remain untested.",
    }
    out = BASE / "actual-image-curvature-fourform-grade18-full-eight-stream-rank.json"
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(out))


if __name__ == "__main__":
    main()
