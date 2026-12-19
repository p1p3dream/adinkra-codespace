#!/usr/bin/env python3
"""Check proven ordinary null joint-kernel directions against the coupled Euler complex."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from math import gcd,prod
from pathlib import Path
import subprocess
import time

from replay_ordinary_null_weyl_dependencies import P,sha
from verify_weyl_zero_candidate_physical_euler import verify_shared_couplings


def read(f):
    return json.loads(f.read_text())


def write(f,x):
    with f.open("x") as out:json.dump(x,out,indent=2,sort_keys=True);out.write("\n")


def accept(work,vector,schedule,route,tables):
    f=work/"sealed.json"
    if not f.is_file():return None
    c=read(f)
    if c["combination"]!=vector:return None
    assert c["curvature"]=="weyl" and c["evaluation"]=="literal"
    assert int(c["primorial"])==prod(P) and 0<=int(c["integer_coefficient_bound"])<prod(P)
    assert gcd(c["common_denominator"],prod(P))==1
    residual=work/"residual.jsonl"
    for p in (schedule,route,tables,residual): assert c["cards_and_plan_hashes"][p.name]==sha(p)
    fields=[json.loads(s) for s in residual.read_text().splitlines()]
    assert [r["prime"] for r in fields]==P
    assert all(not r["errors"] and r["routes"]==16 and r["kind"]=="literal-null-output" for r in fields)
    sums=[sum(r["all_nonzero_rows_by_PBW_degree_0_32"]) for r in fields]
    assert sums==[c["counts_by_prime"][str(p)] for p in P]
    assert c["characteristic_zero_identity"]==(not any(sums))
    return {"zero_Weyl":not any(sums),"literal_receipt_sha256":sha(f),"literal_report_sha256":sha(residual),
            "counts_by_prime":c["counts_by_prime"]}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("settler_pid",type=int)
    p.add_argument("--joint-input",type=Path)
    p.add_argument("--output-tag",default="physical-survivors")
    args=p.parse_args()
    b=args.root.resolve()
    w=b/"p0-weyl"
    run=w/"physical-Euler-continuation"
    joint=args.joint_input or w/"verified-joint-chain/joint/verified-null-kernel.json"
    print("Waiting for",joint,"from process",args.settler_pid,flush=True)
    while not joint.is_file():
        if not Path(f"/proc/{args.settler_pid}/stat").is_file():
            raise RuntimeError("joint-kernel settler exited without a receipt")
        time.sleep(8)
    q=read(joint)
    assert q["schema"]=="11d-direct-ordinary-null-three-sector-exact-kernel-v1"
    candidates=q["proven_joint_kernel_basis"]
    if q["exact_rank"] is not None:
        assert q["exact_rank"]+len(candidates)==77
    assert "/" not in args.output_tag and args.output_tag not in (".","..")
    out=run/args.output_tag
    out.mkdir(exist_ok=False)
    cands=out/"basis.json"
    write(cands,{"vectors":candidates,"joint_input_sha256":sha(joint)})
    fromdir=run/"data"
    spans=fromdir/"probe-span-proof.json"
    assert read(spans)["weyl"]["rank"]==54
    coupling=verify_shared_couplings(*(fromdir/k for k in [
        "chart-checks.json","prolongation-null-fixture.json","null-clifford-section-complete-fixture.json",
        "null-rational-maps-and-minors.json","reduced-null-physical-module-verification-v2.json"]))
    source=b/"p0-full"
    route=w/"route.txt"
    schedule=b/"ordinary-p0-schedule.json"
    tables=b/"exact-export/tables.bin"
    cards={j:read((source/f"exact-source-column-{j:02}.bin").with_suffix(".json")) for j in range(77)}
    checked={}
    for v in candidates:
        j=v["free_column"]
        assert j not in checked
        vector=v["vector"]
        assert all(cards[k]["schedule_sha256"]==sha(schedule) for k,_,_ in vector)
        if all(cards[k]["compact_terms"]==0 and cards[k]["rows_sha256"]==sha256(b"").hexdigest()
               for k,_,_ in vector):
            result={"zero_Weyl":True,"proof":"all input columns have exact zero highest null source"}
        else:
            result=None
            for old in (run/f"exact-Weyl-basis-literal/dep{j}",run/f"canary{j}"):
                result=accept(old,vector,schedule,route,tables)
                if result:break
            if result is None:
                need=max(9000,3600+sum(23*cards[k]["compact_terms"] for k,_,_ in vector)//2**20)
                while int(subprocess.check_output(["nvidia-smi","-i","0","--query-gpu=memory.free",
                                                   "--format=csv,noheader,nounits"],text=True))<need:
                    time.sleep(3)
                f=out/f"dep{j}"
                subprocess.run(["python3",run/"replay_ordinary_null_weyl_dependencies.py",cands,source,
                                schedule,route,tables,run/"combo-literal",f,str(j),"--literal"],check=True)
                result=accept(f,vector,schedule,route,tables)
        checked[j]={**result,"vector":vector,
                    "physical_curvature_in_coupled_Euler":[0,0,0] if result["zero_Weyl"] else None}
        print("Physical Euler direction",j,
              "zero curvature" if result["zero_Weyl"] else "requires further nonzero-Weyl analysis",flush=True)
    assert len(checked)==len(candidates)
    remain=[j for j,r in checked.items() if not r["zero_Weyl"]]
    write(out/"sealed.json",{"schema":"11d-ordinary-null-joint-kernel-physical-Euler-replay-v1",
                            "joint_input_sha256":sha(joint),"joint_rank_exact":q["exact_rank"],
                            "weyl_quotient_span_sha256":sha(spans),"independent_coupling_replay":coupling,
                            "verified_directions":checked,"require_further_Euler_checks":remain,
                            "entire_exact_kernel_physically_trivial":q["exact_rank"] is not None and not remain,
                            "scope":"Coupled ordinary smooth-null Einstein, gravitino and four-form equations only."})


if __name__=="__main__":
    main()
