#!/usr/bin/env python3
"""Exact all-row twenty-channel grade14 longitudinal source calibration."""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

from p06_grade18_geometric_stream_rank import all_rows, exact_rank, nullspace, sparse

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"docs/11d-offshell-work/P06"
RUN=BASE/"curvature-fourform-grade14-geometric-stream-v1"
MANIFEST=BASE/"actual-image-curvature-fourform-grade14-regular-source-manifest.json"
SOURCES=[BASE/"actual-image-curvature-fourform-grade14-q1-theta16-00100-copies.json",
         BASE/"actual-image-curvature-fourform-grade14-q2-theta18-00010-copies.json",
         BASE/"actual-image-curvature-fourform-grade14-q2-theta18-10100-hook.json",
         BASE/"actual-image-curvature-fourform-grade14-q3-theta20-20100-copies.json",
         BASE/"actual-image-curvature-fourform-grade14-two-s-dressed-existing-payloads.json",
         BASE/"actual-image-curvature-fourform-grade14-q4-theta22-20010-copies.json",
         BASE/"actual-image-curvature-fourform-grade14-q4-theta22-30100-source.json",
         BASE/"actual-image-curvature-fourform-grade14-q5-theta24-30010-source.json"]
EXTRA=[("q1-theta16-00100-copy1",16),
       ("q2-theta18-00010-copy1",14),("q2-theta18-10100",14),
       ("q3-theta20-20100-copy1",12),("q3-theta20-20100-copy3",12),
       ("q5-theta24-20100-s1",8),("q6-theta26-20010-s1",6),
       ("q4-theta22-20010-copy1",10),("q4-theta22-20010-copy2",10),("q4-theta22-20010-copy3",10),
       ("q4-theta22-30100",10),("q5-theta24-30010",8)]


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    manifest=json.loads(MANIFEST.read_text())
    assert manifest["passed"] and manifest["source_family_dimension"]==20
    assert all(json.loads(p.read_text())["passed"] for p in SOURCES)
    names=[x["name"] for x in manifest["geometric_calibration_columns"]]+[x[0] for x in EXTRA]
    degrees=[x["formal_degree"] for x in manifest["geometric_calibration_columns"]]+[x[1] for x in EXTRA]
    assert len(names)==20
    cols=[sparse(RUN/f"{name}.bin",d) for name,d in zip(names,degrees)]
    modes={}
    for name,_ in EXTRA:
        primary=RUN/f"{name}.bin"
        hashes={}
        for mode in ("replay","memcheck","synccheck"):
            assert sha(RUN/f"{name}-{mode}.bin")==sha(primary)
            assert sha(RUN/f"{name}-{mode}.json")==sha(RUN/f"{name}.json")
            if mode in ("memcheck","synccheck"):
                assert (RUN/f"{name}-{mode}.log").read_text().strip().endswith("ERROR SUMMARY: 0 errors")
            hashes[mode]=sha(RUN/f"{name}-{mode}.bin")
        assert sha(RUN/f"{name}-mutation.bin")!=sha(primary)
        modes[name]={"primary":sha(primary),"four_modes":hashes,
                     "mutation":sha(RUN/f"{name}-mutation.bin")}
    branches={}
    for branch,op in (("plus",1),("minus",2)):
        rank,witness,count=exact_rank(cols,(op,3))
        kernel=nullspace([x["row"] for x in witness],20)
        assert rank==3 and len(kernel)==17
        assert all(sum(row[i]*v[i] for i in range(20))==0
                   for _,_,row in all_rows(cols,(op,3)) for v in kernel)
        joint,jw,jcount=exact_rank(cols,(op,3,0))
        assert joint==6
        branches[branch]={"C_rank":rank,"C_kernel_dim":17,"C_rows_checked":count,
                          "C_integer_kernel_basis":kernel,"C_witnesses":witness,
                          "C_plus_Fhat_rank":joint,"constrained_longitudinal120_image_rank":joint-rank,
                          "joint_rows_checked":jcount,"image_witnesses":jw[rank:]}
    out=BASE/"actual-image-curvature-fourform-grade14-full20-rank.json"
    receipt={"schema":"p06-grade14-full20-rank-v1","passed":True,
             "complete_grade14":True,"ordered_columns":names,"extra_four_modes":modes,
             "branches":branches,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in [MANIFEST]+SOURCES},
             "scope":"Exact all-row source and image rank on all twenty typed strict regular-G4 channels at p=z longitudinal120. No regular grade14 source channels remain. No null selector, cross-grade, image-only descent, singular-lift or off-shell claim."}
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(out))


if __name__=="__main__":main()
