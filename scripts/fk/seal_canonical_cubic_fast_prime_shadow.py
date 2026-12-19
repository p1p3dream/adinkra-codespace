#!/usr/bin/env python3
"""Verify literal paired resident cubic shadow runs before judging fast prime folding."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
from statistics import mean
import struct

from verify_canonical_resident_cubic import PLAN,PRIMES,ROWS,TELEMETRY,load


def paired(root,group,start,end,archived=None):
    g=f"{group:02}"
    name=f"g{g}-word0-abba-" if end==1 else f"g{g}-words{start}-{end}-abba-"
    rows=f"cubic-g{g}-w{start:05}-{end:05}.json"
    payload,meta=None,None
    timings=[]
    for i in range(4):
        f=root/f"{name}{i}"
        r,b,h=load(f/rows)
        assert r["group"]==group and r["word_start"]==start and r["next_word"]==r["word_end_exclusive"]==end
        assert r["canonical_cubic_block_hook"] and r["resident_cubic_hook"]
        assert r["active_rows_per_column"]==r["rows_per_column"]==ROWS and r["plan_sha256"]==PLAN
        assert r["primes"]==PRIMES and r["source_gauge_profile"]=="first-cartesian-axis"
        assert r["source_momentum_chart"]=="default" and not r["fused_gauge_refinement"]
        z={k:v for k,v in r.items() if k not in TELEMETRY}
        if i==0:
            assert len(b)==3*len(r["ordinals"])*ROWS*8
            for j,(x,y) in enumerate(struct.iter_unpack("<II",b)):
                p=PRIMES[j//(len(r["ordinals"])*ROWS)]
                assert x<p and y<p
            payload,meta=b,z
            if archived is not None:
                for k in ("ordinals","rows_sha256","source_sha256_by_lane","raw_terms_by_lane"):
                    assert archived[k]==r[k],k
                assert archived["gaussian_cells"]==len(b)//8
        else:
            assert payload==b and meta==z
        wall,*other=map(float,f.with_suffix(".time").read_text().split())
        assert len(other)==2 and 0<r["cuda_kernel_ms"]<=1000*wall
        assert all(v>=0 for v in other)
        timings.append(dict(fast_prime=i in (1,2),process_wall_seconds=wall,
                            kernel_seconds=r["cuda_kernel_ms"]/1000,
                            report_sha256=h))
    def avg(field,mode):
        return mean(t[field] for t in timings if t["fast_prime"]==mode)
    seconds={k:{n:avg(k,m) for n,m in (("baseline",False),("fold",True))}
             for k in ("process_wall_seconds","kernel_seconds")}
    return dict(group=group,words=[start,end],rows_sha256=sha256(payload).hexdigest(),
                gaussian_cells=len(payload)//8,source_sha256_by_lane=meta["source_sha256_by_lane"],
                raw_terms_by_lane=meta["raw_terms_by_lane"],trials=timings,means=seconds,
                independent_archived_row_parity=archived is not None)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--late",action="store_true")
    a=p.parse_args()
    ar=json.loads((a.root/"three-lane-replay.json").read_bytes())["replays"][0]
    assert ar["group"]==8 and ar["words"]==[0,1] and ar["block_kernel"]
    canary=json.loads((a.root/"near30-canary-result.json").read_bytes())
    assert canary["pinned_primes"]==PRIMES and canary["cases"]==811032 and not canary["mismatches"]
    cases=[paired(a.root,8,0,1,ar)]
    if a.late:
        cases.append(paired(a.root,36,111,114))
    z=dict(schema="11d-canonical-cubic-fast-prime-matched-shadow-v1",
           shared_device_active_production=True,same_binary_ABBA=True,both_widths_tested=a.late,
           binary_sha256=(a.root/"built.sha256").read_text().split()[0],
           full_word_continuation_claim=False,production_switch_claim=False,
           arithmetic_canary=canary,pairs=cases)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
