#!/usr/bin/env python3
"""Exact eight-geometric plus second q1-copy grade14 source rank."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import sparse, exact_rank, nullspace, all_rows

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
RUN=BASE/"curvature-fourform-grade14-geometric-stream-v1"
MANIFEST=BASE/"actual-image-curvature-fourform-grade14-regular-source-manifest.json"
SOURCE=BASE/"actual-image-curvature-fourform-grade14-q1-theta16-00100-copies.json"
CALIBRATION=BASE/"actual-image-curvature-fourform-grade14-geometric-stream-rank.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    manifest=json.loads(MANIFEST.read_text())
    source=json.loads(SOURCE.read_text())
    assert source["passed"] and source["geometric_equals_factor_times_copy2"]==8
    assert json.loads(CALIBRATION.read_text())["passed"]
    entries=manifest["geometric_calibration_columns"]
    names=[e["name"] for e in entries]+["q1-theta16-00100-copy1"]
    degrees=[e["formal_degree"] for e in entries]+[16]
    columns=[sparse(RUN/f"{n}.bin",d) for n,d in zip(names,degrees)]
    extra=names[-1];primary=RUN/f"{extra}.bin"
    modes={}
    for mode in ("replay","memcheck","synccheck"):
        assert sha(RUN/f"{extra}-{mode}.bin")==sha(primary)
        assert sha(RUN/f"{extra}-{mode}.json")==sha(RUN/f"{extra}.json")
        if mode in ("memcheck","synccheck"):
            assert (RUN/f"{extra}-{mode}.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
        modes[mode]=sha(RUN/f"{extra}-{mode}.bin")
    assert sha(RUN/f"{extra}-mutation.bin")!=sha(primary)
    branches={}
    for branch,op in (("plus",1),("minus",2)):
        rank,witness,count=exact_rank(columns,(op,3))
        kernel=nullspace([x["row"] for x in witness],9)
        assert rank==3 and len(kernel)==6
        assert all(sum(row[i]*v[i] for i in range(9))==0
                   for _,_,row in all_rows(columns,(op,3)) for v in kernel)
        joint,jw,jcount=exact_rank(columns,(op,3,0))
        assert joint==6
        branches[branch]={"constraint_rank":rank,"constraint_kernel_dim":6,
                          "constraint_rows_checked":count,"integer_kernel_basis":kernel,
                          "constraint_witnesses":witness,"constraint_plus_Fhat_rank":joint,
                          "constrained_longitudinal_Fhat_rank":joint-rank,
                          "joint_rows_checked":jcount,"joint_image_witnesses":jw[rank:]}
    branch_kernels_equal=(branches["plus"]["integer_kernel_basis"]==
                          branches["minus"]["integer_kernel_basis"])
    out=BASE/"actual-image-curvature-fourform-grade14-nine-column-rank.json"
    receipt={"schema":"p06-grade14-nine-column-rank-v1","passed":True,
             "complete_grade14":False,"ordered_columns":names,
             "q1_extra_four_mode_sha256":modes,
             "q1_extra_mutation_sha256":sha(RUN/f"{extra}-mutation.bin"),
             "branch_integer_kernels_equal":branch_kernels_equal,
             "branches":branches,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (MANIFEST,SOURCE,CALIBRATION)},
             "scope":"Exact all-row source and Fhat rank for eight geometric plus one independent q1 theta16 copy, at p=z longitudinal120. Eleven regular channels remain. No complete grade14 or null-selector claim."}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(out))


if __name__=="__main__":main()
