#!/usr/bin/env python3
"""Close the ordinary 77-column rank if a single-field minor meets the exact upper bound."""
from argparse import ArgumentParser
import json
from pathlib import Path
import shutil
import subprocess
import time
import numpy as np

from audit_ordinary_null_weyl_rank import rank
from extend_ordinary_weyl_null_prime_replay import rows
from replay_ordinary_null_weyl_dependencies import P,sha


def read(f):
    return json.loads(f.read_text())


def write(f,x):
    with f.open("x") as out:json.dump(x,out,indent=2,sort_keys=True);out.write("\n")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("early_joint",type=Path)
    p.add_argument("early_fourform",type=Path)
    a=p.parse_args()
    root=a.root.resolve()
    p0=root/"p0-weyl"
    g=p0/"matter-combo-v2"
    out=p0/"physical-Euler-continuation/adaptive-joint-rank"
    out.mkdir(exist_ok=False)
    cert=p0/"weyl-exact-replay/sealed-rank-36.json"
    early=read(a.early_joint)
    early_fourform=read(a.early_fourform)
    w=read(cert)
    assert early["schema"]=="11d-exact-direct-ordinary-null-early-joint-certificate-v1"
    assert early["weyl_seal_sha256"]==sha(cert)==early_fourform["weyl_seal_sha256"]
    basis=w["kernel_basis"]
    run=out.parent
    inputs=out/"weyl-basis.json"
    write(inputs,{"vectors":basis,"exact_Weyl_rank_sha256":sha(cert)})
    route=p0/"matter/ordinary-G4-with-null-scale.txt"
    assert early_fourform["scale_completed_route_sha256"]==sha(route)
    source=root/"p0-full"
    schedule=root/"ordinary-p0-schedule.json"
    tables=root/"exact-export/tables.bin"
    caps={j:23*read(source/f"exact-source-column-{j:02}.json")["compact_terms"] for j in range(77)}
    cases={};report={}
    prime=P[0]
    # Freeze earliest successful eight-prime cards where available. The
    # primary queue continues independently and may finish another case.
    def available(j):
        return next((d for d in (g/f"dep{j}",g/f"wide/dep{j}")
                     if (d/"sealed.json").is_file() and (d/"sealed.json").stat().st_size),None)

    def measure(v):
        j=v["free_column"]
        dest=out/"rows"/f"dep{j}"
        dest.mkdir(parents=True,exist_ok=True)
        d=available(j)
        if d is None:
            size=sum(caps[c] for c,_,_ in v["vector"])
            assert shutil.disk_usage("/dev/shm").free>size+2**30
            need=max(9800,4900+size//2**20)
            while int(subprocess.check_output(["nvidia-smi","-i","0","--query-gpu=memory.free",
                                               "--format=csv,noheader,nounits"],text=True))<need:
                d=available(j)
                if d is not None:break
                time.sleep(3)
            if d is None:
                print(f"GPU one-field rank screen direction {j}, {size} input bytes",flush=True)
                subprocess.run(["python3",run/"replay_ordinary_null_weyl_dependencies.py",inputs,source,
                                schedule,route,tables,run/"combo-one-field",dest,str(j),"--curvature","four-form",
                                "--first-field-only","--stage-root","/dev/shm"],check=True)
                d=dest
        s=read(d/"sealed.json")
        assert s["curvature"]=="four-form" and s["combination"]==v["vector"] and s["free_column"]==j
        assert s.get("evaluation","scalar-gauge-residual")=="scalar-gauge-residual"
        assert all(s["cards_and_plan_hashes"][f.name]==sha(f) for f in (route,schedule,tables,d/"residual.jsonl"))
        fields=[json.loads(s) for s in (d/"residual.jsonl").read_text().splitlines()]
        primes=[x["prime"] for x in fields]
        assert primes in ([prime],P)
        assert not fields[0]["errors"] and fields[0]["routes"]==2618
        if len(primes)==1:
            assert s["characteristic_zero_identity"] is None
        if d!=dest:
            for filename in ("sealed.json","residual.jsonl",f"weyl-c00-p{prime}.rows"):
                shutil.copy2(d/filename,dest/filename)
        m,h=rows(dest,prime,0)
        cases[j]=m
        report[j]={"projection_sha256":h,"literal_field_count":len(primes),
                   "receipt_sha256":sha(dest/"sealed.json"),"residual_report_sha256":sha(dest/"residual.jsonl")}

    priorities=sorted(basis,key=lambda v:(available(v["free_column"]) is None,
                   sum(caps[j] for j,_,_ in v["vector"])))
    for v in priorities:measure(v)
    ordering=sorted(cases)
    mat=np.stack([cases[i] for i in ordering],axis=1)
    r,c,d=rank(mat,prime)
    rr,cc,det=rank(mat[np.ix_(r,c)],prime)
    assert rr==cc==list(range(len(r))) and d==det and any(d)
    upper=len(basis)-len(early_fourform["vectors"])
    assert len(c)<=upper
    early_kernel=early["independent_kernel_basis_on_measured_directions"]
    joint_lower=w["rank_characteristic_zero"]+len(c)+early["rarita_rank_on_early_G4_kernel"]
    exact=joint_lower+len(early_kernel)==77
    assert exact==(len(c)==upper)
    proof={"schema":"11d-direct-ordinary-null-three-sector-exact-kernel-v1",
           "rank_lower_bound":joint_lower,"exact_rank":joint_lower if exact else None,
           "weyl_rank":w["rank_characteristic_zero"],"four_form_rank_lower_bound_on_Weyl":len(c),
           "four_form_rank_exact_on_Weyl":len(c) if exact else None,
           "Rarita_rank_lower_bound_on_Weyl_and_G4":early["rarita_rank_on_early_G4_kernel"],
           "proven_joint_kernel_basis":[{"free_column":v[-1][0],"vector":v} for v in early_kernel],
           "one_field_minor":{"prime":prime,"ordered_free_columns":[ordering[i] for i in c],
                              "buckets":r,"determinant":d},
           "measurements":report,"early_exact_upper_cert_sha256":sha(a.early_joint),
           "early_four_form_exact_nullity_basis_sha256":sha(a.early_fourform),
           "weyl_exact_sha256":sha(cert),
           "scope":"Exact only when the actual G4 pivot count complements the six preverified literal G4 identities. No single-field zeros infer characteristic-zero relations. Pure B5 null fibre; no generic off-shell assertion."}
    write(out/"sealed.json",proof)
    print("Exact null joint rank" if exact else "Null joint rank lower bound",joint_lower,flush=True)


if __name__=="__main__":
    main()
