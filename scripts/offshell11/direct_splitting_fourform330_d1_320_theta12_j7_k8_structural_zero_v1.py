#!/usr/bin/env python3
"""Check k8 correction source support on selected j7 rows."""

from hashlib import sha256
import json
from pathlib import Path
import sys


ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as operator
import direct_splitting_fourform330_d1_320_theta12_j7_j5scalar_copy_response_12p as selected
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch


BASE=ROOT/"results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    spinor,inverse=old.source_maps()
    masks,pair_path=selected.target_masks(spinor)
    masks=[dict(item,target_type="16",w_covectors=((0,1),(2,-1)))
           for item in masks]
    _,action=batch.probe.actions()
    counts={}
    for typ,branch in (("36","36"),("84","84p"),
                       ("84","84n"),("126","126")):
        query=operator.query(masks,typ,branch,"d0",8,action,spinor,inverse,{})
        counts[branch]={"nonzero_coefficient_cells":sum(len(rows)
                         for by in query.values() for rows in by.values()),
                        "allocated_source_keys":sum(len(by) for by in query.values())}
    assert all(row["nonzero_coefficient_cells"]==0 for row in counts.values())
    independent=BASE/"theta12_k7_preadjoint_radical_identity_independent_v1.json"
    assert independent.exists()
    report={
        "schema":"direct-splitting-fourform330-theta12-j7-k8-structural-zero-v1",
        "passed":True,
        "target_j7_selected_masks":44,
        "source_radical_degree":8,
        "k8_branch_query_counts":counts,
        "bindings":{str(path.relative_to(ROOT)):digest(path)
                    for path in (pair_path,batch.W,batch.PHASE,independent)},
        "boundary":"All k8 external branches have zero preadjoint coefficient support on the 44 selected j7 W16 copy0-minus-copy2 rows. This does not say k8 is zero on other target sectors or prove full first-lift closure.",
    }
    out=BASE/"theta12_j7_k8_structural_zero_v1.json"
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(out.relative_to(ROOT)),
                      "sha256":digest(out),"counts":counts}))


if __name__=="__main__":main()
