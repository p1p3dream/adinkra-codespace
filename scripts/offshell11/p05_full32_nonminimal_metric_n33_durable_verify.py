#!/usr/bin/env python3
"""Verify durable signed N33 checkpoints and scalar without rerunning any operator."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

import p05_full32_nonminimal_metric_n33_ind as D


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--workdir",type=Path,required=True)
    x=p.parse_args()
    root=x.workdir
    assert not (root/"exclusive.lock").exists()
    f=root/"receipt.json"
    d=json.loads(f.read_text())
    assert d["prime"]==D.P and d["disk_cap"]==D.O.DISK_CAP
    assert d["pair_word_cap_per_power"]==D.O.WORK_CAP and d["cofactor_live_request_cap"]==D.T.CAP
    checkpoint_files={}
    for s in d["stages"]:
        stage=s["stage"]
        if stage in ("A1","A2","A3") and s["status"]=="done":
            q=root/f"{stage}.bin"
            assert q.stat().st_size==12*s["output_terms"]
            assert D.T.hfile(q)==s["output_sha256"]
            checkpoint_files[stage]=s["output_sha256"]
        if stage=="angular-poly":
            q=root/"angular-poly.bin"
            assert q.stat().st_size==12*s["terms"] and D.T.hfile(q)==s["sha256"]
            checkpoint_files[stage]=s["sha256"]
        if stage in ("top","requests") and s["status"]=="done":
            m=root/stage/"manifest"
            assert D.T.hfile(m)==s["manifest_sha256"]
            head,one=m.read_text().splitlines()
            assert head.split()[-2:]==["1","1"]
            _,i,n=map(int,one.split())
            q=root/stage/f"run-{i}.bin"
            assert q.stat().st_size==12*n and n==s["final_terms"]
            assert D.T.hfile(q)==s["final_sha256"]
            checkpoint_files[stage]=s["final_sha256"]
    ans=dict(run_receipt_sha256=D.T.hfile(f),checkpoint_files_sha256=checkpoint_files)
    if "blocker" in d:
        ans.update(blocker=d["blocker"],cofactor_coverage=None)
        print(json.dumps(ans,indent=2))
        return
    r=root/"cofactor-checkpoints.jsonl"
    assert D.T.hfile(r)==d["cofactor_files_sha256"]
    info=d["request_manifest"]
    req=q
    assert checkpoint_files["requests"]==info["sha256"]
    pairs=np.memmap(req,mode="r",dtype=[("key","<u8"),("coefficient","<u4")])
    assert len(pairs)==info["requests"]
    last=0
    for i in range(0,len(pairs),200000):
        v=pairs[i:i+200000]
        assert int(v["key"][0])>last and (v["key"][1:]>v["key"][:-1]).all()
        assert ((v["coefficient"]>0)&(v["coefficient"]<D.P)).all()
        last=int(v["key"][-1])
    total=0
    end=0
    ranges=list(map(json.loads,r.read_text().splitlines()))
    for part in ranges:
        lo,hi=part["range"]
        assert lo==end and lo<hi<=len(pairs)
        assert part["requests_sha256"]==info["sha256"]
        assert part["first_last_keys"]==[int(pairs["key"][lo]),int(pairs["key"][hi-1])]
        total=(total+part["partial"])%D.P
        assert total==part["sum"]
        end=hi
    assert len(ranges)==d["cofactor_ranges"] and end==len(pairs)
    assert d["cofactor_coverage"]==[0,end] and total==d["raw_N33"]
    k="p05_full32_nonminimal_metric_frame_contraction-20261203.json"
    src=D.R.DIR/k
    assert D.T.hfile(src)==D.FILES[k]
    denom=json.loads(src.read_text())["finite_comparison_common_denominator"]
    ind=(-total*pow(16*denom,-1,D.P))%D.P
    orth=26824*(ind-2715)%D.P
    assert ind==d["independent_N33"] and orth==d["orthogonal_N33"]
    ans.update(cofactor_ranges=len(ranges),cofactor_coverage=[0,end],raw_N33=total,
               independent_N33=ind,orthogonal_N33=orth)
    print(json.dumps(ans,indent=2))


if __name__=="__main__":
    main()
