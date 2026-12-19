#!/usr/bin/env python3
"""Lift matching projected kernel vectors to Gaussian rational replay candidates."""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd,lcm
from pathlib import Path
import json
import numpy as np

from audit_ordinary_null_weyl_rank import PRIMES,mul
from reconstruct_physical_x5_scalar_candidates import crt,bounded_fraction


def main():
    p=ArgumentParser(description=__doc__)
    for name in ("rank_report","rows","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    raw=a.rank_report.read_bytes()
    card=json.loads(raw)
    cols=card["columns"]
    fields={f["prime"]:f for f in card["fields"]}
    base=fields[PRIMES[0]]["pivot_columns"]
    piv=[cols.index(c) for c in base]
    free=[j for j in range(len(cols)) if j not in piv]
    solved={}
    for p in PRIMES:
        f=fields[p]
        assert f["pivot_columns"]==base, "different pivot columns by prime"
        rows=f["selected_buckets"]
        dense=[]
        for j in cols:
            wire=(a.rows/f"weyl-c{j:02}-p{p}.rows").read_bytes()
            assert sha256(wire).hexdigest()==f["rows_sha256"][str(j)]
            dense.append(np.frombuffer(wire,dtype="<u4").reshape(4096,2).astype(np.int64))
        A=np.stack(dense,axis=1)
        S=A[rows].copy()
        # Gauss-Jordan on the authenticated minor, retaining all free columns.
        for i,j in enumerate(piv):
            x,y=map(int,S[i,j])
            v=pow((x*x+y*y)%p,-1,p)
            S[i,:,0],S[i,:,1]=mul(S[i],(x*v%p,-y*v%p),p)
            for k in range(len(piv)):
                if k!=i:
                    u,v=map(int,S[k,j])
                    d,e=mul(S[i],(u,v),p)
                    S[k,:,0]=(S[k,:,0]-d)%p
                    S[k,:,1]=(S[k,:,1]-e)%p
        assert np.array_equal(S[:,piv,0],np.eye(len(piv),dtype=np.int64)) and not np.any(S[:,piv,1])
        for j in free:
            acc=A[:,j].copy()
            for i,k in enumerate(piv):
                r,t=mul(A[:,k],tuple(map(int,S[i,j])),p)
                acc[:,0]=(acc[:,0]-r)%p;acc[:,1]=(acc[:,1]-t)%p
            assert not np.any(acc), "free coefficient did not replay all projected rows"
        solved[p]=S
    result=[];failed=[]
    for j in free:
        all_values={}
        miss=[]
        for i,k in enumerate(piv):
            z=[]
            for w in (0,1):
                rr,M=crt([int(-solved[p][i,j,w])%p for p in PRIMES],PRIMES)
                x=bounded_fraction(rr,M)
                if x is None:miss.append([cols[k],w])
                z.append(x)
            if any(z):all_values[cols[k]]=z
        if miss:
            failed.append({"free_column":cols[j],"unlifted_coefficients":miss})
            continue
        d=lcm(*(q.denominator for v in all_values.values() for q in v))
        rows=[[c,int(x*d),int(y*d)] for c,(x,y) in all_values.items()]
        rows.append([cols[j],d,0])
        div=gcd(*(k for row in rows for k in row[1:]))
        result.append({"free_column":cols[j],"vector":[[c,x//div,y//div] for c,x,y in rows]})
    q={"schema":"11d-ordinary-null-Weyl-projected-kernel-replay-candidates-v1",
       "rank_report_sha256":sha256(raw).hexdigest(),"captured_columns":cols,"pivots":base,
       "vectors":result,"reconstruction_failed":failed,
       "scope":"All projected constraints checked at three primes. Vectors need literal uncompressed ordinary residual replays to prove a kernel."}
    with a.output.open("x") as f:json.dump(q,f,indent=2,sort_keys=True);f.write("\n")
    print(f"{len(result)} projected candidate vectors, {len(failed)} unresolved lifts")


if __name__=="__main__":
    main()
