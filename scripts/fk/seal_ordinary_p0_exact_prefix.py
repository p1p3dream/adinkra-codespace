#!/usr/bin/env python3
"""Exact CRT source bounds, dependency replay and Weyl rank for the first five columns."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd,lcm,prod
from pathlib import Path
from struct import pack
import json
import numpy as np

from audit_p0_capture_and_weyl_scalar import DT,PRIMES,sid,col

M=prod(PRIMES)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def get(root,i):
    f=col(root,i)
    payload=f.read_bytes()
    q=np.frombuffer(payload,dtype=DT)
    assert all(not x["a"] and not x["b"] and x["spin"]<32 and int(x["mask"]).bit_count()==12 for x in q)
    vals={(int(x["spin"]),int(x["mask"])):sid(x) for x in q}
    assert len(vals)==len(q)
    return vals


def prepare(sources,dest,schedule):
    out={}
    for j in range(5):
        d=json.loads(col(sources,j).with_suffix(".json").read_text())
        assert d["rows_sha256"]==digest(col(sources,j))
        p=schedule["channel_plans"][schedule["columns"][j]["channel"]]
        assert d["retained_word_ordinals"]==[w["word_ordinal"] for w in p["words"]]
        # A resident terminal contains each key at most once, with a
        # signed int64 coefficient. The complete homogeneous schedule
        # therefore bounds each final source coefficient independently.
        bound=(1<<63)*sum(abs(w["coefficient"]) for w in p["words"])
        assert 2*bound<M
        val=get(sources,j)
        assert max(map(abs,val.values()),default=0)<=bound
        out[j]=val
    comb=defaultdict(int)
    for j,c in [(3,1),(4,-1)]:
        for k,v in out[j].items():comb[k]+=c*v
    wire=b"".join(bytes((0,0,f))+pack("<I",m)+v.to_bytes(16,"little",signed=True)
                  for (f,m),v in sorted(comb.items()) if v)
    dest.mkdir(exist_ok=True,parents=True)
    col(dest,3).write_bytes(wire)


def bound(route,root_peak,field):
    paths=defaultdict(list)
    all_words=set()
    for line in route.read_text().splitlines():
        depth,*row=map(int,line.split())
        w=tuple(row[:depth]);m,x,u,y,v=row[depth:]
        assert m.bit_count()==1
        paths[w].append((Q(x,u),Q(y,v)))
        all_words.update(w[:i] for i in range(len(w)+1))
    assert 2*root_peak<min(PRIMES)
    p=field["prime"]
    assert 2*field["max_exact_node_lifting_bound"]<p
    assert len(all_words)==len(field["node_L1_DFS"])
    z=lcm(*(n.denominator for rows in paths.values() for a,b in rows for n in (a,b)))
    Y=sum(n*sum(2*z*(abs(x)+abs(y)) for x,y in paths[w])
          for w,n in zip(sorted(all_words),field["node_L1_DFS"]))
    # C inverse has magnitude 1/2. D* has right multiplication l1 <=4,
    # and the final D_j at most 2. Clear 4*route denominators.
    assert gcd(4*z,M)==1 and Y==int(Y)
    return 4*z,10*int(Y)


def seal(a):
    schedule=json.loads(a.schedule.read_text())
    prepare(a.sources,a.combination,schedule)
    cases=[]
    for j in [0,1,2,3,4,"3-4"]:
        root=a.combination if j=="3-4" else a.sources
        obs=a.combo_rows/"result.jsonl" if j=="3-4" else a.measured/f"c{j}.jsonl"
        actual=3 if j=="3-4" else j
        fields=[json.loads(x) for x in obs.read_text().splitlines()]
        root_peak=max(map(abs,get(root,actual).values()),default=0)
        d=[]
        for f in fields:
            den,coef=bound(a.route,root_peak,f)
            assert coef<M and f["errors"]==0
            n=sum(f["all_nonzero_rows_by_PBW_degree_0_16"])
            assert (n!=0)==(j in [3,4])
            d.append({"p":f["prime"],"row_count":n,"common_denominator":den,"integer_bound":coef})
        assert len(d)==3 and [x["p"] for x in d]==PRIMES
        cases.append({"column_or_combo":j,"compact_root_maximum":root_peak,"fields":d,
                      "source_sha256":digest(col(root,actual)),"receipt_sha256":digest(obs)})
    q={"schema":"11d-ordinary-Weyl-null-first5-exact-kernel-v1",
       "scope":"Fixed pure p0 ordinary Weyl scalar-preserving residual, with full literal zero replay, not generic momentum.",
       "rank_characteristic_zero":1,"kernel_basis":[[[0,1]],[[1,1]],[[2,1]],[[3,1],[4,-1]]],
       "cases":cases,"route_sha256":digest(a.route),"prime_product":str(M)}
    with a.out.open("x") as f:json.dump(q,f,indent=2,sort_keys=True);f.write("\n")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["prepare","seal"])
    for k in ("sources","measured","schedule","route","combination","combo_rows","out"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    if a.mode=="prepare":prepare(a.sources,a.combination,json.loads(a.schedule.read_text()))
    else:seal(a)


if __name__=="__main__":
    main()
