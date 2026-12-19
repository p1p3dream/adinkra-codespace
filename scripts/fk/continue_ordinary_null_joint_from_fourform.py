#!/usr/bin/env python3
"""Verify the projected four-form kernel and stream compensated Rarita rows."""
from argparse import ArgumentParser
import json
from math import gcd,prod
from pathlib import Path
import subprocess
import time

from replay_ordinary_null_weyl_dependencies import P,sha


def read(p):
    return json.loads(p.read_text())


def write(p,data):
    p.parent.mkdir(exist_ok=True,parents=True)
    with p.open("x") as f:json.dump(data,f,indent=2,sort_keys=True);f.write("\n")


def accept(root,v,route,mode,tables,schedule):
    cert=root/"sealed.json"
    if not cert.is_file():return None
    c=read(cert)
    if c["combination"]!=v["vector"]:return None
    assert c.get("evaluation","scalar-gauge-residual")=="scalar-gauge-residual"
    assert c["curvature"]==mode
    assert c["free_column"]==v["free_column"]
    assert int(c["primorial"])==prod(P)
    assert int(c["integer_coefficient_bound"])<prod(P)
    assert gcd(c["common_denominator"],prod(P))==1
    inputs=c["cards_and_plan_hashes"]
    for path in (route,tables,schedule,root/"residual.jsonl"):
        assert inputs[path.name]==sha(path)
    rs=[json.loads(s) for s in (root/"residual.jsonl").read_text().splitlines()]
    assert [r["prime"] for r in rs]==P
    assert all(r["errors"]==0 for r in rs)
    counts=[sum(r["all_nonzero_rows_by_PBW_degree_0_32"]) for r in rs]
    assert counts==[c["counts_by_prime"][str(p)] for p in P]
    assert c["characteristic_zero_identity"]==not_any(counts)
    null_source=int(c["input_l1_bound"])<prod(P) and not_any(r["source_p0_squared_terms"] for r in rs)
    return {"receipt":str(cert),"sha256":sha(cert),"literal_identity":not_any(counts),
            "exact_zero_null_source":null_source}


def not_any(x):
    return not any(x)


def main():
    a=ArgumentParser(description=__doc__)
    a.add_argument("root",type=Path)
    a.add_argument("primary_pid",type=int)
    a.add_argument("--settle-only",action="store_true")
    a.add_argument("--work-tag",default="verified-joint-chain")
    args=a.parse_args()
    root=args.root.resolve()
    base=root/"p0-weyl"
    primary=base/"matter-combo-v2"
    rarita_prior=base/"rarita-compensated-replay"
    assert "/" not in args.work_tag and args.work_tag not in (".","..")
    work=base/args.work_tag
    work.mkdir(exist_ok=args.settle_only)
    primary_finished=(work/"rarita/finished.json" if args.settle_only else primary/"wide/finished_utc")
    print("Waiting for",primary_finished,"from live process",args.primary_pid,flush=True)
    while not primary_finished.is_file():
        if not Path(f"/proc/{args.primary_pid}/stat").is_file():
            raise RuntimeError("four-form producer is terminal without a complete receipt")
        time.sleep(10)
    w=base/"weyl-exact-replay/sealed-rank-36.json"
    groute=base/"matter/ordinary-G4-with-null-scale.txt"
    rroute=root/"null-rarita-compensated"
    gout=work/"four-form-rank-report.json"
    tables=root/"exact-export/tables.bin"
    schedule=root/"ordinary-p0-schedule.json"
    if not args.settle_only:
        subprocess.run(["python3",base/"audit_ordinary_null_fourform_on_weyl.py",w,groute,gout,
                        primary,primary/"wide"],check=True)
        g=read(gout)
        assert not g["unmeasured_free_columns"]
    cards={j:read(root/f"p0-full/exact-source-column-{j:02}.json")["compact_terms"] for j in range(77)}

    def run(v,mode,dest,route,candidates=gout):
        need=max(11500,4500+sum(cards[j]*23 for j,_,_ in v["vector"])//(1<<20))
        while int(subprocess.check_output(["nvidia-smi","-i","0","--query-gpu=memory.free",
                                           "--format=csv,noheader,nounits"],text=True))<need:
            time.sleep(3)
        print(f"literal {mode}, free {v['free_column']}, support {len(v['vector'])}, output {dest}",flush=True)
        subprocess.run(["python3",primary/"verified-wrapper.py",candidates,root/"p0-full",schedule,route,tables,
                        primary/"combo-touched",dest,str(v["free_column"]),"--curvature",mode],check=True)
        return accept(dest,v,route,mode,tables,schedule)

    if not args.settle_only:
        dependencies=[]
        pending_g4=[]
        for v in sorted(g["vectors"],key=lambda v:sum(cards[j] for j,_,_ in v["vector"])):
            j=v["free_column"]
            old=[rarita_prior/"pilot-known-zero",primary/"pilot-known-zero",rarita_prior/"new-dep18-G4",
                 primary/f"dep{j}",primary/f"wide/dep{j}"]
            # The historical first-five positive control used free label 0
            # for 6A0-A1+A2; replay it once under its canonical label 2.
            if j==2:old=[d for d in old if d.name!="pilot-known-zero"]
            r=next((t for d in old if (t:=accept(d,v,groute,"four-form",tables,schedule))),None)
            if r is None:r=run(v,"four-form",work/f"g4/dep{j}",groute)
            if not r["literal_identity"]:
                pending_g4.append(j)
                continue
            dependencies.append({**v,"four_form":r})
        rank_g=g["joint_rank_characteristic_zero_lower_bound"]-read(w)["rank_characteristic_zero"]
        verified={"schema":"11d-ordinary-null-G4-on-exact-Weyl-kernel-literal-v1",
                  "input_report_sha256":sha(gout),"basis":dependencies,
                  "g4_rank_lower_bound":rank_g,"unverified":pending_g4+g["failed_projected_lifts"],
                  "g4_rank_exact":rank_g if rank_g+len(dependencies)==len(g["covered_free_columns"]) else None}
        write(work/"g4/verified-basis.json",verified)
        print(f"literal G4 rank on Weyl kernel: {verified['g4_rank_exact']}",flush=True)
        for v in dependencies:
            j=v["free_column"]
            if v["four_form"]["exact_zero_null_source"]:continue
            for i in range(3):
                r=rroute/f"probe-{i}.txt"
                dest=work/f"rarita/dep{j}/probe{i}"
                prior=rarita_prior/f"dep{j}/probe{i}"
                receipt=accept(prior,v,r,"rarita",tables,schedule) or run(v,"rarita",dest,r)
                dest.mkdir(exist_ok=True,parents=True)
                write(dest/"accepted.json",receipt)
        write(work/"rarita/finished.json",{"g4_input_sha256":sha(work/"g4/verified-basis.json"),
                                         "completed":"all literal Weyl/G4 zero combinations available in the measured span"})
    rreport=work/"rarita/projected-report.json"
    subprocess.run(["python3",base/"audit_ordinary_null_rarita_on_joint.py",w,work/"g4/verified-basis.json",
                    work/"rarita",rroute,tables,schedule,rreport],check=True)
    r=read(rreport)
    full=[];rejected=[]
    for v in r["vectors"]:
        j=v["free_column"]
        if v["exact_source_zero_by_linearity"]:
            full.append({**v,"rarita_zero_reason":"exact zero highest null source"})
            continue
        passes=[]
        for i in range(3):
            route=rroute/f"probe-{i}.txt"
            old=rarita_prior/f"cancellation/probe{i}"
            prior=accept(old,v,route,"rarita",tables,schedule) if j==18 else None
            result=prior or run(v,"rarita",work/f"joint/dep{j}/probe{i}",route,rreport)
            passes.append(result)
        if all(p["literal_identity"] for p in passes):
            full.append({**v,"rarita":passes})
        else:
            rejected.append(j)
    rank_all=r["joint_rank_lower_bound"]
    write(work/"joint/verified-null-kernel.json",{"schema":"11d-direct-ordinary-null-three-sector-exact-kernel-v1",
          "projected_report_sha256":sha(rreport),"rank_lower_bound":rank_all,
          "exact_rank":rank_all if rank_all+len(full)==77 else None,
          "proven_joint_kernel_basis":full,"rejected_projected_lifts":rejected,
          "scope":"Full ordinary Weyl, G4 and Rarita gauge descent at nonzero null momentum; not an off-shell or Euler certificate."})


if __name__=="__main__":
    main()
