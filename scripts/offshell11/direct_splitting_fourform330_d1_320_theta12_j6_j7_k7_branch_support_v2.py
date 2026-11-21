#!/usr/bin/env python3
"""Count actual nonzero preadjoint coefficients, not allocated empty keys."""

from hashlib import sha256
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as j6
import direct_splitting_fourform330_d1_320_theta12_j7_j5scalar_copy_response_12p as j7
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch


BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    spinor,inverse=old.source_maps()
    targets6,paths6=j6.target_rows(spinor)
    targets7,path7=j7.target_masks(spinor)
    targets7=[dict(item,target_type="16",w_covectors=((0,1),(2,-1)))
              for item in targets7]
    _,action=batch.probe.actions()
    support={}
    for typ,branch in (("36","36"),("84","84p"),
                       ("84","84n"),("126","126")):
        q6=j6.query(targets6,typ,branch,"d0",7,action,spinor,inverse,{})
        q7=j6.query(targets7,typ,branch,"d0",7,action,spinor,inverse,{})
        support[branch]={
            "j6_allocated_source_keys":sum(len(by) for by in q6.values()),
            "j7_allocated_source_keys":sum(len(by) for by in q7.values()),
            "j6_nonzero_coefficient_cells":sum(len(rows) for by in q6.values()
                                               for rows in by.values()),
            "j7_nonzero_coefficient_cells":sum(len(rows) for by in q7.values()
                                               for rows in by.values()),
            "j6_nonempty_source_keys":sum(bool(rows) for by in q6.values()
                                          for rows in by.values()),
            "j7_nonempty_source_keys":sum(bool(rows) for by in q7.values()
                                          for rows in by.values()),
        }
    assert [support[b]["j6_nonzero_coefficient_cells"] for b in ("36","84p","84n","126")] == [0,0,1040,0]
    assert [support[b]["j7_nonzero_coefficient_cells"] for b in ("36","84p","84n","126")] == [0,0,833,0]
    assert [support[b]["j6_allocated_source_keys"] for b in ("36","84p","84n","126")] == [0,3734,3734,0]
    assert [support[b]["j7_allocated_source_keys"] for b in ("36","84p","84n","126")] == [0,2800,2800,0]
    paths=[*paths6,path7,batch.W,batch.PHASE]
    old_receipt=BASE/"theta12_j6_j7_k7_branch_support_v1.json"
    report={"schema":"direct-splitting-fourform330-theta12-j6-j7-k7-branch-support-v2",
            "passed":True,"target_j6_channels":89,"target_j7_masks":44,
            "support":support,
            "bindings":{str(path.relative_to(ROOT)):digest(path) for path in (*paths,old_receipt)},
            "boundary":"Preadjoint selected-target support only. Earlier v1 reported allocated dictionary keys as query cells; most were empty. All 84p,36,126 coefficient cells vanish before source-basis projection; 84n has genuine nonzero coefficients. A highest-coefficient mutation cannot break an identically zero 84p functional."}
    output=BASE/"theta12_j6_j7_k7_branch_support_v2.json"
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),"support":support}))


if __name__=="__main__":main()
