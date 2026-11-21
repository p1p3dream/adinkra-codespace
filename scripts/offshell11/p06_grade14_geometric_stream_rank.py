#!/usr/bin/env python3
"""Exact all-row eight-column geometric grade14 calibration rank."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import all_rows, exact_rank, nullspace, sparse

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
RUN=BASE/"curvature-fourform-grade14-geometric-stream-v1"
MANIFEST=BASE/"actual-image-curvature-fourform-grade14-regular-source-manifest.json"
CYCLIC=BASE/"actual-image-curvature-fourform-grade14-geometric-cyclic-independent-audit.json"


def sha(path:Path)->str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main()->None:
    manifest=json.loads(MANIFEST.read_text())
    assert manifest["passed"] and manifest["source_family_dimension"]==20
    assert json.loads(CYCLIC.read_text())["manifest_sha256"]==sha(MANIFEST)
    entries=manifest["geometric_calibration_columns"]
    assert len(entries)==8
    columns=[]; modes={}; reports={}
    for entry in entries:
        name,degree=entry["name"],entry["formal_degree"]
        primary=RUN/f"{name}.bin"
        report_path=RUN/f"{name}.json"
        report=json.loads(report_path.read_text())
        assert report["passed"] and report["source_grade"]==degree
        assert report["matrix_cells"]==report["matrix_checks"]==1639960
        columns.append(sparse(primary,degree))
        hash_primary=sha(primary)
        mode_hashes={}
        for mode in ("replay","memcheck","synccheck"):
            binary=RUN/f"{name}-{mode}.bin"
            mode_report=RUN/f"{name}-{mode}.json"
            assert sha(binary)==hash_primary and sha(mode_report)==sha(report_path)
            if mode in ("memcheck","synccheck"):
                assert (RUN/f"{name}-{mode}.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
            mode_hashes[mode]=sha(binary)
        mutant=RUN/f"{name}-mutation.bin"
        mutant_report=json.loads((RUN/f"{name}-mutation.json").read_text())
        assert mutant_report["passed"] and mutant_report["source_grade"]==degree
        assert sha(mutant)!=hash_primary
        modes[name]={"primary_sha256":hash_primary,"four_mode_identity":mode_hashes,
                     "mutation_sha256":sha(mutant)}
        reports[name]={"image_nonzero":report["image_nonzero"],
                       "membership_nonzero":report["membership_nonzero"],
                       "mutation_membership_nonzero":mutant_report["membership_nonzero"]}
    branches={}
    for branch,op in (("plus",1),("minus",2)):
        rank,witness,row_count=exact_rank(columns,(op,3))
        kernel=nullspace([x["row"] for x in witness],8)
        assert len(kernel)==8-rank
        assert all(sum(row[i]*v[i] for i in range(8))==0
                   for _,_,row in all_rows(columns,(op,3)) for v in kernel)
        image_rank,image_witness,image_rows=exact_rank(columns,(op,3,0))
        branches[branch]={"constraint_rank":rank,"constraint_nullity":8-rank,
                          "constraint_witnesses":witness,"constraint_rows_checked":row_count,
                          "integer_kernel_basis":kernel,
                          "constraint_plus_image_rank":image_rank,
                          "image_rank_on_constraint_kernel":image_rank-rank,
                          "image_witnesses":image_witness[rank:],
                          "constraint_plus_image_rows_checked":image_rows}
    receipt={"schema":"p06-grade14-geometric-stream-rank-v1","passed":True,
             "complete_g14":False,"ordered_columns":[x["name"] for x in entries],
             "manifest_sha256":sha(MANIFEST),"cyclic_audit_sha256":sha(CYCLIC),
             "modes":modes,"reports":reports,"branches":branches,
             "scope":"Exact all-row C_sigma/Fhat rank on eight geometric regular descendants at p=z longitudinal120. Twelve non-geometric channels remain. No complete grade14 constrained kernel, null selector, or universal inference."}
    out=BASE/"actual-image-curvature-fourform-grade14-geometric-stream-rank.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(out))


if __name__=="__main__":main()
