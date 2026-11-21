#!/usr/bin/env python3
"""Independent proof canaries for the ordinary pure-null source and Weyl worker."""
from argparse import ArgumentParser
from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from struct import iter_unpack,pack
import numpy as np

PRIMES=[1073741783,1073741723,1073741719]
DT=np.dtype([("a","u1"),("b","u1"),("spin","u1"),("mask","<u4"),("lo","<u8"),("hi","<u8")],align=False)
MASK64=(1<<64)-1
COLS=(1,2,15,16,17,18)


def sid(z):
    return int(z["lo"])+(int(z["hi"])<<64)-((1<<128) if int(z["hi"])>>63 else 0)


def col(root,j):
    return root/f"exact-source-column-{j:02}.bin"


def source_pilot(exact,gpu):
    out={}
    M=int(np.prod(np.array(PRIMES,dtype=object)))
    for j in COLS:
        f=col(exact,j); g=col(gpu,j)
        c=json.loads(g.with_suffix(".json").read_bytes())
        v=np.memmap(f,dtype=DT,mode="r")
        w=v[(v["a"]==0)&(v["b"]==0)]
        raw=defaultdict(int)
        for z in w:raw[int(z["spin"]),int(z["mask"])]+=sid(z)
        x={k:v%M for k,v in raw.items() if v%M}
        payload=g.read_bytes()
        assert c["rows_sha256"]==sha256(payload).hexdigest()
        dv=np.frombuffer(payload,dtype=DT)
        assert all(not z["a"] and not z["b"] for z in dv)
        y={(int(z["spin"]),int(z["mask"])):sid(z)%M for z in dv}
        assert len(y)==len(dv)==c["compact_terms"] and x==y
        assert len(w)==c["raw_visited_terminal_terms"]
        out[j]={"raw_pure_p0_terms":len(w),"collected_terms":len(x),"rows_sha256":c["rows_sha256"]}
    return out


def mix(x):
    x=(x^(x>>30))*0xbf58476d1ce4e5b9&MASK64
    x=(x^(x>>27))*0x94d049bb133111eb&MASK64
    return x^(x>>31)


def xor_sign(bits,j,right):
    return (-1)**((bits>>(j+1)).bit_count() if right else (bits&((1<<j)-1)).bit_count())


def mul(a,b,p):
    x,y=a;u,v=b
    return (x*u-y*v)%p,(x*v+y*u)%p


def accumulate(dest,key,v,p):
    old=dest.get(key,(0,0))
    z=((old[0]+v[0])%p,(old[1]+v[1])%p)
    if any(z):
        dest[key]=z
    else:
        dest.pop(key,None)


def parity(tables,raw_input,rows):
    # Independent exact small one-route canary: D0 times a genuine degree
    # twelve ordered exterior word, preserving both resulting bands.
    data=tables.read_bytes()
    assert data[:8]==b"X5EXACT1"
    words=iter(x[0] for x in iter_unpack("<I",data[8:]))
    operand=np.frombuffer(raw_input.read_bytes(),dtype=DT)
    assert len(operand)==1
    f,mask=int(operand[0]["spin"]),int(operand[0]["mask"])
    weights=sid(operand[0])
    report={}
    for p in PRIMES:
        assert next(words)==p
        C=[[(next(words),next(words)) for _ in range(32)] for _ in range(32)]
        B={}
        for i in range(32):
            for j in range(32):
                v=next(words),next(words)
                if any(v):B[i,j]=v
                for _ in range(20):next(words)
        def action(mask,d,z,right=False):
            if not mask&(1<<d):
                yield mask|(1<<d),mul(z,(xor_sign(mask,d,right),0),p)
            for j in range(32):
                if mask&(1<<j) and (d,j) in B:
                    x=mul(z,B[d,j],p)
                    yield mask^(1<<j),mul(x,(xor_sign(mask,j,right),0),p)
        obs={}
        for g in range(32):
            for m,z in action(mask,0,mul((weights,0),C[f][g],p)):
                accumulate(obs,(g,m),z,p)
        m={}
        for (g,j),z in obs.items():
            if g in (0,15):
                for d in (0,15):
                    for m1,y in action(j,d,mul(z,(0,(p-1)//2),p),right=True):
                        accumulate(m,m1,y,p)
        res=obs.copy()
        for j,z in m.items():
            for d in range(32):
                for k,x in action(j,d,(-z[0],-z[1]),right=True):
                    accumulate(res,(d,k),x,p)
        assert res
        ss={}
        for (d,k),v in res.items():
            h=mix((d<<32)^k^0x04a2b7995c3d1e75)
            z=tuple(-x for x in v) if h>>63 else v
            accumulate(ss,h&4095,z,p)
        expected=b"".join(pack("<II",*ss.get(j,(0,0))) for j in range(4096))
        got=(rows/f"weyl-c00-p{p}.rows").read_bytes()
        assert got==expected
        report[p]={"observed_rows":len(obs),"scalar_section_terms":len(m),"literal_residual_rows":len(res),
                   "all_4096_GPU_buckets_equal":True,"sha256":sha256(got).hexdigest()}
    return report


def main():
    a=ArgumentParser(description=__doc__)
    for k in ("tables","synthetic","synthetic_out","exact","gpu","out"):
        a.add_argument(k,type=Path)
    p=a.parse_args()
    q={"schema":"11d-ordinary-null-Weyl-device-pilots-v1",
       "source_capture_comparison":source_pilot(p.exact,p.gpu),
       "scalar_section_full_coefficient_comparison":parity(p.tables,p.synthetic,p.synthetic_out)}
    with p.out.open("x") as f:
        json.dump(q,f,indent=2,sort_keys=True)
        f.write("\n")


if __name__=="__main__":
    main()
