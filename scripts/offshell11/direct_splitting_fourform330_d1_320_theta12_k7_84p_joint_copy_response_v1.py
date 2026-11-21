#!/usr/bin/env python3
"""Stream shared k7/84p correction columns on selected j6 and j7 targets."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta12_j6_full89_copy_response as previous
import direct_splitting_fourform330_d1_320_theta12_j7_j5scalar_copy_response_12p as j7
import direct_splitting_fourform330_d1_320_theta12_j5_guided_rows as old
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
from direct_splitting_fourform330_d1_320_theta10_remaining_scalar_gate import pair,q

BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
MIN_FREE_BYTES = 15*2**30


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--start",type=int,required=True)
    parser.add_argument("--count",type=int,default=8)
    args=parser.parse_args()
    assert 0<=args.start<47 and 1<=args.count<=47-args.start
    free=shutil.disk_usage(ROOT).free
    if free<MIN_FREE_BYTES:
        raise RuntimeError(f"disk guard: {free/2**30:.3f} GiB < 15 GiB")
    highest_path=BASE/"theta12_source_highest_fast_k5_84.json"
    highest=json.loads(highest_path.read_text())
    assert highest["passed"] and len(highest["basis"])==47
    spinor,inverse_spinor=old.source_maps()
    targets6,pair_paths=previous.target_rows(spinor)
    targets7,target7_path=j7.target_masks(spinor)
    targets7=[dict(item,target_type="16",w_covectors=((0,1),(2,-1)))
              for item in targets7]
    _,inverse_action=batch.probe.actions()
    query6=previous.query(targets6,"84","84p","d0",7,
                          inverse_action,spinor,inverse_spinor,{})
    query7=previous.query(targets7,"84","84p","d0",7,
                          inverse_action,spinor,inverse_spinor,{})
    chosen=[[[active,radical,
              -(q(coefficient) if isinstance(coefficient,list)
                else int(coefficient))]
             for radical,active,coefficient in highest["basis"][copy]]
            for copy in range(args.start,args.start+args.count)]
    values6=old.evaluate(query6,"84",chosen,len(targets6))
    values7=old.evaluate(query7,"84",chosen,len(targets7))
    report={
        "schema":"direct-splitting-fourform330-theta12-k7-84p-j6-j7-copy-response-v1",
        "passed":True,
        "kind":"correction",
        "branch":"84p",
        "mode":"d0",
        "source_radical_degree":7,
        "start":args.start,
        "count":args.count,
        "total_highest_copies":47,
        "j6_target_rows":targets6,
        "j7_target_masks":[{k:v for k,v in item.items() if k not in ("target_type","w_covectors")}
                           for item in targets7],
        "j6_query_support":sum(len(rows) for rows in query6.values()),
        "j7_query_support":sum(len(rows) for rows in query7.values()),
        "basis_supports":[len(vector) for vector in chosen],
        "j6_responses":[[[pair(value) for value in row] for row in column]
                        for column in values6],
        "j7_responses":[[[pair(value) for value in row] for row in column]
                        for column in values7],
        "disk_free_before_gib":round(free/2**30,3),
        "bindings":{str(path.relative_to(ROOT)):digest(path)
                    for path in (highest_path,*pair_paths,target7_path,
                                 batch.W,batch.PHASE)},
        "boundary":"Shared k7/84p normalization on 89 selected j6 invariant channels and 44 selected j7 physical masks. No full target or first-lift claim.",
    }
    output=BASE/f"theta12_k7_84p_j6_j7_copy{args.start:02d}_{args.count:02d}_v1.json"
    output.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n")
    print(json.dumps({"receipt":str(output.relative_to(ROOT)),
                      "sha256":digest(output),"copies":len(chosen),
                      "j6_nonzero":sum(any(value for row in column for value in row)
                                      for column in values6),
                      "j7_nonzero":sum(any(value for row in column for value in row)
                                      for column in values7),
                      "free_gib":round(free/2**30,3)}))


if __name__=="__main__":main()
