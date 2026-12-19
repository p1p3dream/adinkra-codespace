#!/usr/bin/env python3
"""Return verified field bases of the small ordered-pair stabilizer kernels."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import struct


def solve(rows,n,p):
    piv={}
    for raw in sorted(rows,key=len):
        u={c:v%p for c,v in raw.items() if v%p}
        while u:
            i=min(u)
            a=u[i]
            if i not in piv:
                b=pow(a,-1,p)
                piv[i]={j:v*b%p for j,v in u.items()}
                break
            for j,v in piv[i].items():
                z=(u.get(j,0)-a*v)%p
                if z:
                    u[j]=z
                else:
                    u.pop(j,None)
    free=sorted(set(range(n))-piv.keys())
    columns=[]
    for c in free:
        x=[0]*n; x[c]=1
        for i,row in sorted(piv.items(),reverse=True):
            x[i]=-sum(v*x[j] for j,v in row.items() if j!=i)%p
        assert all(sum(x[i]*v for i,v in row.items())%p==0 for row in rows)
        assert all(x[j]==int(j==c) for j in free)
        columns.append([[j,v] for j,v in enumerate(x) if v])
    return {"rank":len(piv),"nullity":len(free),"free_columns":free,"kernel_sparse_columns":columns,
            "nonzero_pivot_certifies_field_rank":True,"kernel_substituted_in_every_input_row":True}


def certify(stage, primes=(257,509)):
    header=(stage/"manifest.json").read_bytes()
    m=json.loads(header)
    tag=m["schema"]
    assert tag in ("11d-frozen-Einstein-pair-stabilizer-stage-v1","11d-frozen-Rarita-pair-stabilizer-stage-v1")
    sector=tag.split("-")[2]
    expected=42 if sector=="Einstein" else 89
    out={}
    for r,d in sorted(m["bands"].items(),key=lambda item:int(item[0])):
        raw=(stage/f"g{r}-signed-coo.bin").read_bytes()
        assert sha256(raw).hexdigest()==d["sha256"] and len(raw)==12*d["signed_entries"]
        rows=[{} for _ in range(d["rows"])]
        for i,j,x in struct.iter_unpack("<IIi",raw):
            assert i<len(rows) and j<d["columns"] and j not in rows[i] and x
            rows[i][j]=x
        res={str(p):solve(rows,d["columns"],p) for p in primes}
        assert all(x["nullity"]==d["required_kernel_dimension"] for x in res.values())
        print(r,d["columns"],d["required_kernel_dimension"],flush=True)
        out[r]={"matrix_sha256":d["sha256"],"characteristic_zero_nullity_from_covariants":d["required_kernel_dimension"],
                "fields":res}
    assert sum(z["characteristic_zero_nullity_from_covariants"] for z in out.values())==expected
    return {"schema":f"11d-frozen-{sector}-pair-stabilizer-two-field-bases-v1",
            "stage_sha256":sha256(header).hexdigest(),"bands":out,
            "field_bases_cover_full_rational_dimension":True,"total_stabilizer_input_dimension":expected,
            "physical_F_residual_run":False,"independent_frozen_K_claim":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--prime",type=int,action="append")
    a=p.parse_args()
    primes=tuple(a.prime or (257,509))
    assert len(primes)==len(set(primes)) and all(p in (257,509,1000000007,1000000009) for p in primes)
    z=certify(a.stage,primes)
    with a.output.open("x") as out:
        json.dump(z,out,sort_keys=True,separators=(",",":"))
        out.write("\n")
