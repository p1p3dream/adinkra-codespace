#!/usr/bin/env python3
"""Selected j7 W16 copy0-minus-copy2 k8 correction preadjoint audit."""

from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_theta12_j6_j7_k7_84p_support_independent_v1 as helper

BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"
OUT=BASE/"theta12_k8_j7_selected_preadjoint_zero_independent_v1.json"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    spinor,inverse=helper.source.source_maps()
    masks,pair_path=helper.j7.target_masks(spinor)
    assert len(masks)==44
    _,action=helper.batch.probe.actions()
    branches=(("36","36"),("84","84p"),("84","84n"),("126","126"))
    original=[dict(mask,target_type="16",w_covectors=((0,1),(2,-1))) for mask in masks]
    mutated=[dict(mask,target_type="16",w_covectors=((0,1),(2,1))) for mask in masks]
    counts={}
    for typ,branch in branches:
        response=helper.query(original,branch,action,spinor,inverse,typ,8)
        counts[branch]=helper.count(response)
    assert counts=={"36":0,"84p":0,"84n":0,"126":0}
    changes={}
    for typ,branch in branches:
        response=helper.query(mutated,branch,action,spinor,inverse,typ,8)
        changes[branch]=helper.count(response)
    assert changes=={"36":444,"84p":0,"84n":0,"126":1028}
    response=helper.query(mutated,"36",action,spinor,inverse,"36",8)
    ext,key,rowid,coefficient=next((ext,key,rowid,value)
                                    for ext,by_key in response.items()
                                    for key,rows in by_key.items()
                                    for rowid,value in rows.items())
    inputs=[pair_path,helper.batch.W,helper.batch.PHASE,helper.batch.probe.ACTIONS]
    report={"schema":"direct-theta12-k8-j7-selected-preadjoint-zero-independent-v1",
            "passed":True,"target_masks":44,"source_radical_degree":8,
            "w_covectors_original":[[0,1],[2,-1]],
            "nonempty_preadjoint_cells_by_branch":counts,
            "w_copy2_sign_mutation":{"w_covectors":[[0,1],[2,1]],
                                     "nonempty_cells_by_branch":changes,
                                     "first_36_nonzero":{"external_index":ext,
                                                         "radical":list(key[0]),
                                                         "active":list(key[1]),
                                                         "target_row":rowid,
                                                         "coefficient":list(coefficient)}},
            "input_sha256":{str(path.relative_to(ROOT)):digest(path) for path in inputs},
            "scope":"All four external branch preadjoint coefficient maps vanish for k8 corrections on the 44 selected j7 W16 copy0-minus-copy2 masks. A one-sign W mutation activates 36 and126, proving the action path is not globally vacuous. This is selected-target only, not all j7 sectors."}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(digest(OUT))


if __name__=="__main__":
    main()
