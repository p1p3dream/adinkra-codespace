#!/usr/bin/env python3
"""Exact all-row rank of the seven geometric grade16 calibration columns."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import sparse, exact_rank, nullspace, all_rows

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-grade16-geometric-stream-v1"
MANIFEST = BASE / "actual-image-curvature-fourform-grade16-regular-manifest.json"
CYCLIC = BASE / "actual-image-curvature-fourform-grade16-cyclic-payload-audit.json"
MUTANTS = BASE / "actual-image-curvature-fourform-grade16-geometric-mutants.json"
OUT = BASE / "actual-image-curvature-fourform-grade16-geometric-stream-rank.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    manifest = json.loads(MANIFEST.read_text())
    assert manifest["passed"] and not manifest["complete_g16"]
    assert json.loads(CYCLIC.read_text())["manifest_sha256"] == sha(MANIFEST)
    assert json.loads(MUTANTS.read_text())["manifest_sha256"] == sha(MANIFEST)
    entries = manifest["available_geometric_columns"]
    assert len(entries) == 7
    columns = []
    modes = {}
    reports = {}
    for entry in entries:
        name, degree = entry["name"], entry["formal_degree"]
        primary = RUN / f"{name}.bin"
        report_path = RUN / f"{name}.json"
        report = json.loads(report_path.read_text())
        assert report["passed"] and report["source_grade"] == degree
        assert report["matrix_cells"] == report["matrix_checks"] == 1639960
        columns.append(sparse(primary, degree))
        mode_hashes = {}
        for mode in ("replay", "memcheck", "synccheck"):
            binary = RUN / f"{name}-{mode}.bin"
            mode_report = RUN / f"{name}-{mode}.json"
            assert sha(binary) == sha(primary)
            assert sha(mode_report) == sha(report_path)
            if mode in ("memcheck", "synccheck"):
                assert (RUN / f"{name}-{mode}.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
            mode_hashes[mode] = sha(binary)
        mutant = RUN / f"{name}-mutation.bin"
        mutant_report = json.loads((RUN / f"{name}-mutation.json").read_text())
        assert mutant_report["passed"] and mutant_report["source_grade"] == degree
        assert sha(mutant) != sha(primary)
        modes[name] = {"primary_sha256": sha(primary), "four_mode_identity": mode_hashes,
                       "mutation_sha256": sha(mutant)}
        reports[name] = {"image_nonzero": report["image_nonzero"],
                         "membership_nonzero": report["membership_nonzero"],
                         "mutation_membership_nonzero": mutant_report["membership_nonzero"]}
    results = {}
    for branch, operator in (("plus", 1), ("minus", 2)):
        rank, witness, rows = exact_rank(columns, (operator, 3))
        kernel = nullspace([x["row"] for x in witness], 7)
        assert len(kernel) == 7 - rank
        assert all(sum(row[i] * vector[i] for i in range(7)) == 0
                   for _, _, row in all_rows(columns, (operator, 3)) for vector in kernel)
        image_rank, image_witness, image_rows = exact_rank(columns, (operator, 3, 0))
        results[branch] = {"constraint_rank": rank,
                           "constraint_nullity": 7 - rank,
                           "constraint_witnesses": witness,
                           "constraint_rows_checked": rows,
                           "integer_kernel_basis": kernel,
                           "constraint_plus_image_rank": image_rank,
                           "image_rank_on_constraint_kernel": image_rank - rank,
                           "image_witnesses": image_witness[rank:],
                           "constraint_plus_image_rows_checked": image_rows}
    assert results["plus"]["integer_kernel_basis"] == results["minus"]["integer_kernel_basis"]
    report = {"schema": "p06-grade16-geometric-stream-rank-v1", "passed": True,
              "complete_g16": False,
              "ordered_columns": [e["name"] for e in entries],
              "manifest_sha256": sha(MANIFEST),
              "cyclic_audit_sha256": sha(CYCLIC),
              "mutants_sha256": sha(MUTANTS),
              "modes": modes,
              "reports": reports,
              "branches": results,
              "scope": "Exact all-row rank only on seven geometric regular descendants at p=z longitudinal120. Six additional channels are missing. No complete grade16 C_sigma kernel, null selector, or universal inference."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
