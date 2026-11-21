#!/usr/bin/env python3
"""Reconstruct and substitute integral representatives of every pair kernel vector."""

from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import struct


@lru_cache(None)
def rational(primes, values):
    M=prod(primes)
    BOUND=isqrt(M//2)
    a=sum(v*(M//p)*pow(M//p,-1,p) for p,v in zip(primes,values,strict=True))%M
    if not a:
        return 0,1
    r,s,t,u=M,a,0,1
    while s>BOUND:
        q=r//s
        r,s,t,u=s,r-q*s,u,t-q*u
    if u<0:
        s,u=-s,-u
    assert 0<u<=BOUND and gcd(s,u)==1 and (s-u*a)%M==0
    return s,u


def run(stage,bases):
    raw=(stage/"manifest.json").read_bytes(); m=json.loads(raw)
    sources=[v.read_bytes() for v in bases]
    reports=[json.loads(v) for v in sources]
    assert all(b["stage_sha256"]==sha256(raw).hexdigest() for b in reports)
    sector=m["schema"].split("-")[2]
    report={}
    for k,band in sorted(m["bands"].items(),key=lambda x:int(x[0])):
        fields=sorted([(int(p),d) for b in reports for p,d in b["bands"][k]["fields"].items()])
        primes=tuple(i for i,d in fields)
        assert len(primes)==len(set(primes))
        x=fields[0][1]
        assert all(d["free_columns"]==x["free_columns"] and d["nullity"]==band["required_kernel_dimension"] for i,d in fields)
        matrix=(stage/f"g{k}-signed-coo.bin").read_bytes()
        assert sha256(matrix).hexdigest()==band["sha256"]
        cols=[[] for i in range(band["columns"])]
        for i,j,v in struct.iter_unpack("<IIi",matrix):
            cols[j].append((i,v))
        output=[]
        for free,*vectors in zip(x["free_columns"],*(d["kernel_sparse_columns"] for p,d in fields),strict=True):
            dictionaries=[dict(v) for v in vectors]
            keys=set().union(*dictionaries)
            ratios={c:rational(primes,tuple(d.get(c,0) for d in dictionaries)) for c in keys}
            scale=lcm(*(u for s,u in ratios.values()))
            X={c:s*(scale//u) for c,(s,u) in ratios.items() if s}
            assert all(X.get(c,0)==int(c==free)*scale for c in x["free_columns"])
            rem=defaultdict(int)
            for j,s in X.items():
                for i,v in cols[j]:
                    rem[i]+=v*s
            assert not any(rem.values())
            output.append({"free_column":free,"column_scale":scale,"integral_entries":sorted(X.items())})
        print(sector,k,len(output),max(q["column_scale"] for q in output),flush=True)
        report[k]={"matrix_sha256":band["sha256"],"rows_per_substitution":band["rows"],"rational_basis":output}
    return {"schema":"11d-frozen-pair-characteristic-zero-stabilizer-bases-v1","sector":sector,
            "stage_sha256":sha256(raw).hexdigest(),"field_basis_sha256":[sha256(br).hexdigest() for br in sources],"bands":report,
            "dimension":sum(len(v["rational_basis"]) for v in report.values()),
            "full_literal_stabilizer_verified":True,"curvature_residual_applied":False}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for key in ("stage","field_bases","output"):
        p.add_argument(key,type=Path)
    p.add_argument("--also",type=Path,action="append",default=[])
    a=p.parse_args()
    z=run(a.stage,[a.field_bases,*a.also])
    with a.output.open("x") as out:
        json.dump(z,out,separators=(",",":"),sort_keys=True)
        out.write("\n")
