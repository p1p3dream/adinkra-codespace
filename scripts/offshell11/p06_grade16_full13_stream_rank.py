#!/usr/bin/env python3
"""Exact all-row constrained-source and image rank for the complete grade16 family."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import sparse, exact_rank, nullspace, all_rows

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
RUN = BASE / "curvature-fourform-grade16-geometric-stream-v1"
GEO = BASE / "actual-image-curvature-fourform-grade16-geometric-stream-rank.json"
MANIFEST = BASE / "actual-image-curvature-fourform-grade16-regular-manifest.json"
Q1 = BASE / "actual-image-curvature-fourform-grade16-q1-theta18-00100-copies.json"
Q3 = BASE / "actual-image-curvature-fourform-grade16-q3-theta22-20100-copies.json"
AUX = BASE / "actual-image-curvature-fourform-grade16-aux-hook-cyclic.json"
AUX_SOURCE = BASE / "actual-image-curvature-fourform-grade16-aux-hook-sources.json"
Q5_FIELD = BASE / "actual-image-curvature-fourform-grade16-q5-20100-field-pairing.json"
MUTANTS = BASE / "actual-image-curvature-fourform-grade16-extra-mutants.json"
KOSZUL = BASE / "actual-image-curvature-fourform-koszul-finite-presentation.json"
OUT = BASE / "actual-image-curvature-fourform-grade16-full13-stream-rank.json"

EXTRA = [
    ("q1-theta18-00100-copy1", 14),
    ("q3-theta22-20100-copy1", 10),
    ("q3-theta22-20100-copy3", 10),
    ("aux-20010-theta24-copy1", 8),
    ("aux-20010-theta24-copy2", 8),
    ("aux-20100-theta26-copy1", 6),
]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    inputs = (GEO, MANIFEST, Q1, Q3, AUX, AUX_SOURCE, Q5_FIELD, MUTANTS, KOSZUL)
    reports = {path: json.loads(path.read_text()) for path in inputs}
    assert all(reports[path]["passed"] for path in inputs)
    assert reports[KOSZUL]["regular_G4_module_rank"] == 154
    grade_terms = [x for x in reports[KOSZUL]["regular_G4_primitive_by_theta_and_momentum"]
                   if x["theta"] - 2*x["momentum_degree"] == 16]
    assert sum(x["multiplicity"] for x in grade_terms) == 7
    manifest = reports[MANIFEST]
    geometric = [(x["name"], x["formal_degree"]) for x in manifest["available_geometric_columns"]]
    assert len(geometric) == 7 and len(EXTRA) == 6
    assert reports[Q1]["geometric_q1_equals_eight_times_copy2_on_all_masks"]
    assert reports[Q3]["physical_E3_opposite_pairing"] == "9"
    assert reports[Q5_FIELD]["passed"]
    assert len(reports[AUX]["payloads"]) == 3
    names = geometric + EXTRA
    mutant_names = [x["name"] for x in reports[MUTANTS]["entries"]]
    assert mutant_names == [x[0] for x in EXTRA]
    columns=[]
    modes={}
    source_reports={}
    for name, degree in names:
        primary = RUN/f"{name}.bin"
        report_path = RUN/f"{name}.json"
        report = json.loads(report_path.read_text())
        assert report["passed"] and report["source_grade"] == degree
        assert report["matrix_cells"] == report["matrix_checks"] == 1639960
        columns.append(sparse(primary, degree))
        four_mode={}
        for mode in ("replay", "memcheck", "synccheck"):
            assert sha(RUN/f"{name}-{mode}.json") == sha(report_path)
            assert sha(RUN/f"{name}-{mode}.bin") == sha(primary)
            if mode in ("memcheck", "synccheck"):
                assert (RUN/f"{name}-{mode}.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
            four_mode[mode] = sha(RUN/f"{name}-{mode}.bin")
        mutant=RUN/f"{name}-mutation.bin"
        mutation_report=json.loads((RUN/f"{name}-mutation.json").read_text())
        assert mutation_report["passed"] and sha(mutant) != sha(primary)
        modes[name]={"primary_sha256":sha(primary),"four_mode_identity":four_mode,
                     "mutation_sha256":sha(mutant)}
        source_reports[name]={"image_nonzero":report["image_nonzero"],
                              "membership_nonzero":report["membership_nonzero"],
                              "mutation_membership_nonzero":mutation_report["membership_nonzero"]}
    branches={}
    for branch, op in (("plus",1),("minus",2)):
        rank,witness,row_count=exact_rank(columns,(op,3))
        kernel=nullspace([x["row"] for x in witness],13)
        assert len(kernel)==13-rank
        assert all(sum(row[j]*vector[j] for j in range(13))==0
                   for _,_,row in all_rows(columns,(op,3)) for vector in kernel)
        joint_rank,joint_witness,joint_count=exact_rank(columns,(op,3,0))
        branches[branch]={"constraint_rank":rank,"constraint_nullity":13-rank,
                          "constraint_witnesses":witness,"constraint_rows_checked":row_count,
                          "integer_kernel_basis":kernel,
                          "constraint_plus_image_rank":joint_rank,
                          "image_rank_on_constrained_kernel":joint_rank-rank,
                          "additional_image_witnesses":joint_witness[rank:],
                          "joint_rows_checked":joint_count}
    common_kernel = branches["plus"]["integer_kernel_basis"] == branches["minus"]["integer_kernel_basis"]
    report={"schema":"p06-grade16-full13-regular-G4-source-rank-v1","passed":True,
            "complete_grade16_strict_regular_source_family":True,
            "ordered_columns":[name for name,_ in names],
            "branch_results":branches,
            "branch_kernel_bases_identical":common_kernel,
            "modes":modes,"source_reports":source_reports,
            "input_sha256":{str(path.relative_to(ROOT)):sha(path) for path in inputs},
            "scope":"Complete homogeneous grade16 strict regular-G4 source C_sigma and longitudinal120 nonnull image rank, with free nonzero Hom scales on hook columns. No null selector, image-only descent, mixed-grade or off-shell conclusion."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
