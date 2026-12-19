#!/usr/bin/env python3
"""Reconstruct the wider-prime projected matrix without rerunning all 77 basis vectors."""
from argparse import ArgumentParser
from hashlib import sha256
from math import gcd,lcm
from pathlib import Path
import json
import numpy as np

from audit_ordinary_null_weyl_rank import mul,rank
from reconstruct_physical_x5_scalar_candidates import bounded_fraction,crt
from replay_ordinary_null_weyl_dependencies import P


def rows(root,p,j):
    f=root/f"weyl-c{j:02}-p{p}.rows"
    packet=f.read_bytes()
    a=np.frombuffer(packet,dtype="<u4").reshape(4096,2).astype(np.int64)
    assert np.all(a<p)
    return a,sha256(packet).hexdigest()


def form(roots,p,piv):
    a=np.zeros((4096,77,2),dtype=np.int64)
    hashes={}
    for j in piv:
        a[:,j],hashes[f"pivot{j}"]=rows(roots.pivot/f"c{j}",p,0)
        if p in P[:3]:
            b,_=rows(roots.original,p,j)
            assert np.array_equal(a[:,j],b),"new pivot path changed original field"
    for j in range(77):
        if j in piv:continue
        path=roots.deps/f"dep{j}"
        if not (path/"sealed.json").is_file():
            a[:,j],hashes[f"direct{j}"]=rows(roots.pivot/f"c{j}",p,0)
            if p in P[:3]:
                b,_=rows(roots.original,p,j)
                assert np.array_equal(a[:,j],b),"new direct path changed original field"
            continue
        cert=json.loads((path/"sealed.json").read_text())
        x,hashes[f"candidate{j}"]=rows(path,p,0)
        unit=None
        for c,u,v in cert["combination"]:
            if c==j:
                assert unit is None
                unit=(u%p,v%p)
            else:
                assert c in piv, "dependency not on the full ordered pivot subset"
                b,d=mul(a[:,c],(u%p,v%p),p)
                x[:,0]=(x[:,0]-b)%p
                x[:,1]=(x[:,1]-d)%p
        assert unit is not None
        u,v=unit
        if not u and not v:
            raise ValueError(f"source relation {j} has zero free pivot in prime {p}")
        n=pow((u*u+v*v)%p,-1,p)
        a[:,j,0],a[:,j,1]=mul(x,(u*n%p,-v*n%p),p)
        if p in P[:3]:
            b,_=rows(roots.original,p,j)
            assert np.array_equal(a[:,j],b),"bad inversion of a replay combination"
    return a,hashes


def solve(A,p,piv,buckets):
    x=A[buckets].copy()
    for i,j in enumerate(piv):
        a,b=map(int,x[i,j])
        n=pow((a*a+b*b)%p,-1,p)
        x[i,:,0],x[i,:,1]=mul(x[i],(a*n%p,-b*n%p),p)
        for k in range(len(piv)):
            if k==i:continue
            y,z=mul(x[i],tuple(map(int,x[k,j])),p)
            x[k,:,0]=(x[k,:,0]-y)%p
            x[k,:,1]=(x[k,:,1]-z)%p
    return x


def check(A,p,relation):
    a=np.zeros((A.shape[0],2),dtype=np.int64)
    for j,r,i in relation:
        y,z=mul(A[:,j],(r%p,i%p),p)
        a[:,0]=(a[:,0]+y)%p
        a[:,1]=(a[:,1]+z)%p
    return not np.any(a)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["prepare","solve"])
    for k in ("old_rank","original","deps","pivot","output"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    raw=a.old_rank.read_bytes()
    q=json.loads(raw)
    assert q["columns"]==list(range(77))
    piv=q["fields"][0]["pivot_columns"]
    if a.mode=="prepare":
        required=sorted(set(piv) | {j for j in range(77) if not (a.deps/f"dep{j}/sealed.json").is_file()})
        obj={"schema":"11d-null-Weyl-extra-prime-pivot-replay-inputs-v1",
             "vectors":[{"free_column":j,"vector":[[j,1,0]]} for j in required]}
    else:
        store={}
        for p in P:
            A,hashes=form(a,p,piv)
            r,c,d=rank(A,p)
            store[p]={"projected_rank":len(c),"pivots":c,"selected_buckets":r,
                      "minor":d,"inputs":hashes,"A":A}
        size=max(v["projected_rank"] for v in store.values())
        best_candidates=[v for v in store.values() if v["projected_rank"]==size]
        c=best_candidates[0]["pivots"]
        common=[p for p,v in store.items() if v["pivots"]==c]
        assert len(common)>=3
        x={p:solve(store[p]["A"],p,c,store[p]["selected_buckets"]) for p in common}
        vectors=[];bad=[]
        for j in range(77):
            if j in c:continue
            vals={}
            for i,k in enumerate(c):
                z=[bounded_fraction(*crt([int(-x[p][i,j,t])%p for p in common],common)) for t in [0,1]]
                if any(v is None for v in z):
                    bad.append(j);break
                if any(z):vals[k]=z
            if j in bad:continue
            den=lcm(*(z.denominator for pair in vals.values() for z in pair))
            rel=[[k,int(v[0]*den),int(v[1]*den)] for k,v in vals.items()]+[[j,den,0]]
            div=gcd(*(v for r in rel for v in r[1:]))
            rel=[[k,x//div,y//div] for k,x,y in rel]
            if not all(check(v["A"],p,rel) for p,v in store.items()):
                bad.append(j);continue
            vectors.append({"free_column":j,"vector":rel})
        obj={"schema":"11d-ordinary-null-Weyl-eight-prime-projected-kernel-replay-candidates-v1",
             "base_rank_sha256":sha256(raw).hexdigest(),"characteristic_zero_rank_lower_bound":size,
             "pivots":c,"reconstruction_primes":common,"vectors":vectors,
             "failed_lifts":bad,
             "fields":{p:{k:x for k,x in r.items() if k!="A"} for p,r in store.items()},
             "scope":"Extra-prime projected residuals reconstructed using literal basis and combination replays, with every projected row checked. Needs uncompressed replay of any changed lift."}
    with a.output.open("x") as f:json.dump(obj,f,indent=2,sort_keys=True);f.write("\n")


if __name__=="__main__":main()
