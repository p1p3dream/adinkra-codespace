#!/usr/bin/env python3
"""Compose the strict null Rarita probes with Psi=h10,10/2."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json

from prepare_null_scale_compensation import add,gaussian,mul,render


def decode(x):
    a=[]
    while x:
        a.append((x&63)-1)
        x>>=6
    assert all(0<=i<32 for i in a)
    return a[::-1]


def canonical(word,space=False):
    """PBW ordered product, read left to right, with the actual null bracket."""
    cur={0:(Q(1),Q(0))}
    signs=(1,-1,1,-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1,1)
    for j in word:
        nxt={}
        above=lambda m,k: (-1)**((m>>(k+1)).bit_count())
        for m,v in cur.items():
            if not m&(1<<j):
                add(nxt,m|(1<<j),v,above(m,j))
            k=(j&16)+15-j%16
            if 0<=j%16<8 and (j<16 or space) and m&(1<<k):
                add(nxt,m^(1<<k),mul(v,(Q(0),Q(2*signs[j%16]))),above(m,k))
        cur=nxt
    for m,v in cur.items():
        code=0
        for j in range(32):
            if m&(1<<j):code=(code<<6)|(j+1)
        yield code,v


def source(f):
    for line in f.read_text().splitlines():
        n,*data=map(int,line.split())
        w=tuple(data[:n])
        d,*z=data[n:]
        yield w,d,gaussian(z)


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def main():
    p=ArgumentParser(description=__doc__)
    for k in ("h_only","scalar","metric","output"):p.add_argument(k,type=Path)
    a=p.parse_args()
    s=json.loads(a.scalar.read_text())
    h=json.loads((a.h_only/"compiled.json").read_text())
    assert s["schema"]=="11d-literal-strict-Rarita-null-independent-scale-v1"
    assert h["schema"]=="11d-literal-strict-Rarita-null-ordered-probes-v1"
    assert s["strict_A3_plan_sha256"]==h["strict_A3_plan_sha256"]
    assert s["raw_projection_rows_checked"]==h["raw_projection_rows_checked"]
    space=s.get("chart_B5_p1",0)
    assert space in (0,1) and space==h.get("chart_B5_p1",0)
    metric=list(source(a.metric))
    assert metric and all(d.bit_count()==1 for w,d,z in metric)
    a.output.mkdir(exist_ok=False,parents=True)
    receipts=[]
    for i,probe in enumerate(s["probes"]):
        hfile=a.h_only/f"probe-{i}.txt"
        b={}
        for w,m,z in source(hfile):add(b,(w,m),z)
        assert len(b)==h["probes"][i]["routes"]
        scale={}
        for w,d,z in metric:
            for word,*q in probe:
                v=mul(z,gaussian(q))
                t=decode(word)
                assert len(t)==3
                for ordword,c in canonical(t+[d.bit_length()-1],bool(space)):
                    add(scale,(w,ordword),mul(v,c),Q(1,2))
        combined=b.copy()
        for k,z in scale.items():add(combined,k,z)
        out=a.output/f"probe-{i}.txt"
        out.write_bytes(render(combined) if combined else b"")
        receipt={"index":i,"H_only_routes":len(b),"scale_routes":len(scale),
                 "combined_routes":len(combined),"H_only_sha256":sha(hfile),"sha256":sha(out)}
        receipts.append(receipt)
    meta={"schema":"11d-strict-ordinary-null-Rarita-compensated-probes-v1",
          "independent_scale_sha256":sha(a.scalar),"metric_route_sha256":sha(a.metric),
          "H_only_manifest_sha256":sha(a.h_only/"compiled.json"),"scale":"Psi=h10,10/2",
          "scope":"Scale-completed ordinary Rarita covectors at the recorded chart, on scalar variations already satisfying Weyl and ordinary G4 descent.",
          "chart_B5_p1":space,
          "probes":receipts}
    (a.output/"compiled.json").write_text(json.dumps(meta,indent=2,sort_keys=True)+"\n")
    print([(p["H_only_routes"],p["scale_routes"],p["combined_routes"]) for p in receipts])


if __name__=="__main__":
    main()
