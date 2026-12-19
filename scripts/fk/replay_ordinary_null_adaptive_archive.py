#!/usr/bin/env python3
"""Independently reassemble the adaptive ordinary null 77-column rank from archived packets."""
from argparse import ArgumentParser
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import numpy as np

from audit_ordinary_null_weyl_rank import rank
from extend_ordinary_weyl_null_prime_replay import rows
from replay_ordinary_null_weyl_dependencies import P,check_null_chart,sha


def obj(path):
    return json.loads(path.read_text())


def main():
    p=ArgumentParser(description=__doc__)
    for v in ("family_root","adaptive","output"):p.add_argument(v,type=Path)
    a=p.parse_args()
    scripts=Path(__file__).resolve().parent
    w=a.family_root/"ordinary-null-weyl-77"
    b=w/"exact-weyl"
    e=w/"matter/exact-weyl-stage/early-joint-57"
    schedule=b/"archive/ordinary-p0-schedule.json"
    tables=b/"archive/tables.bin"
    check_null_chart(tables)
    with TemporaryDirectory() as t:
        x=Path(t)/"weyl.json"
        subprocess.run([sys.executable,scripts/"seal_ordinary_null_weyl_exact.py",
                        b/"extended-kernel-candidates.json",b/"rank-n77.json",b/"archive/pivot-rows",
                        w/"route.txt",tables,schedule,x,b/"archive/early",b/"archive/revised"],check=True)
        assert x.read_bytes()==(b/"sealed-rank-36.json").read_bytes()
        y=Path(t)/"early.json"
        subprocess.run([sys.executable,scripts/"seal_ordinary_null_early_joint.py",a.family_root,y],check=True)
        assert y.read_bytes()==(e/"sealed-joint-57.json").read_bytes()
    q=obj(a.adaptive/"sealed.json")
    assert q["weyl_exact_sha256"]==sha(b/"sealed-rank-36.json")
    assert q["early_exact_upper_cert_sha256"]==sha(e/"sealed-joint-57.json")
    assert q["early_four_form_exact_nullity_basis_sha256"]==sha(e/"g4-projection.json")
    exact=obj(b/"sealed-rank-36.json")
    v=obj(a.adaptive/"weyl-basis.json")
    assert v["vectors"]==exact["kernel_basis"]
    needed={t["free_column"]:t["vector"] for t in exact["kernel_basis"]}
    route=w/"matter/ordinary-G4-with-null-scale.txt"
    measured=q["measurements"]
    assert {int(j) for j in measured}==set(needed)
    mats=[];prime=P[0]
    for j,t in sorted(measured.items(),key=lambda v:int(v[0])):
        d=a.adaptive/f"rows/dep{j}"
        sealed=d/"sealed.json"
        residual=d/"residual.jsonl"
        c=obj(sealed)
        assert c["free_column"]==int(j) and c["combination"]==needed[int(j)]
        assert c["curvature"]=="four-form" and c.get("evaluation","scalar-gauge-residual")=="scalar-gauge-residual"
        assert sha(sealed)==t["receipt_sha256"] and sha(residual)==t["residual_report_sha256"]
        assert all(c["cards_and_plan_hashes"][f.name]==sha(f) for f in (route,tables,schedule,residual))
        fields=[json.loads(z) for z in residual.read_text().splitlines()]
        assert [z["prime"] for z in fields] in ([prime],P)
        assert t["literal_field_count"]==len(fields) and not fields[0]["errors"]
        if len(fields)==1:assert c["characteristic_zero_identity"] is None
        row,digest=rows(d,prime,0)
        assert t["projection_sha256"]==digest
        mats.append(row)
    J=np.stack(mats,axis=1)
    r,c,d=rank(J,prime)
    selected=J[np.ix_(r,c)]
    rr,cc,det=rank(selected,prime)
    assert rr==cc==list(range(len(r))) and d==det and any(d)
    draft=q["one_field_minor"]
    f=sorted(needed)
    assert draft=={"prime":prime,"ordered_free_columns":[f[i] for i in c],"buckets":r,"determinant":d}
    upper=len(needed)-len(obj(e/"g4-projection.json")["vectors"])
    assert q["four_form_rank_lower_bound_on_Weyl"]==len(c)<=upper
    early=obj(e/"sealed-joint-57.json")
    assert q["proven_joint_kernel_basis"]==[{"free_column":v[-1][0],"vector":v}
                                          for v in early["independent_kernel_basis_on_measured_directions"]]
    k=exact["rank_characteristic_zero"]+len(c)+early["rarita_rank_on_early_G4_kernel"]
    assert q["rank_lower_bound"]==k
    exact_rank=k if len(c)==upper else None
    assert exact_rank==q["exact_rank"]
    proof={"schema":"11d-ordinary-null-adaptive-77-independent-archive-replay-v1",
           "rank_lower_bound":k,"exact_rank":exact_rank,"remaining_kernel_verified":len(q["proven_joint_kernel_basis"]),
           "two_literal_rebuilt_certificates":[sha(b/"sealed-rank-36.json"),sha(e/"sealed-joint-57.json")],
           "adaptively_measured_report_sha256":sha(a.adaptive/"sealed.json"),
           "Weyl_G4_and_Rarita_ranks":[exact["rank_characteristic_zero"],len(c),early["rarita_rank_on_early_G4_kernel"]],
           "minor":draft,"scope":q["scope"]}
    with a.output.open("x") as f:json.dump(proof,f,indent=2,sort_keys=True);f.write("\n")
    print("Reassembled 77-column characteristic-zero rank:",exact_rank,"lower bound:",k)


if __name__=="__main__":
    main()
