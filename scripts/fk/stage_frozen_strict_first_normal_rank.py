#!/usr/bin/env python3
"""Stage the whole top-radical normal obstruction in exact CUDA rank sectors."""

import argparse
from collections import defaultdict
from functools import lru_cache
import hashlib
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from solve_descendant_reduced_null_module import derivative, mul


@lru_cache(None)
def fock_action(word):
    seq=tuple(i for i in range(15,-1,-1) if word>>i&1)
    shift=0
    for d in seq:
        shift^=1<<(d//2)
    dst=np.arange(256,dtype=np.int32)^shift
    angles=[]
    for s in range(256):
        x=s
        z=(1,0)
        for d in seq:
            x,c=derivative(d,x)
            z=mul(z,c)
        assert x==dst[s] and sum(abs(a) for a in z)==1
        angles.append(z)
    phase=np.array(angles,dtype=np.int64)
    return shift,dst,phase


def sectors(terms,rows,cols):
    edges=defaultdict(set)
    for r,c,w,*_ in terms:
        shift=fock_action(w)[0]
        edges[r].add((rows+c,shift))
        edges[rows+c].add((r,shift))
    assert all(rows+i in edges for i in range(cols))
    start=min(edges)
    pending=[start]
    tags={start:0}
    group={0}
    while pending:
        r=pending.pop()
        for s,t in sorted(edges[r]):
            key=tags[r]^t
            if s not in tags:
                tags[s]=key
                pending.append(s)
            else:
                rel=key^tags[s]
                if rel not in group:
                    group.update([rel^x for x in group])
    assert set(tags)==set(edges)
    group=sorted(group)
    addr={}
    reps=[]
    for i in range(256):
        if i not in addr:
            for k,g in enumerate(group):
                addr[i^g]=(len(reps),k)
            reps.append(i)
    assert len(addr)==256
    return tags,group,reps,addr


def write_sparse(path,data):
    cols=data.T.reshape(-1)
    ix=np.flatnonzero(cols)
    coded=(ix.astype("<u8")<<16)|cols[ix].astype("<u8")
    wire=b"FKRCOO01"+struct.pack("<Q",len(coded))+coded.tobytes()
    path.write_bytes(wire)
    return {"file":path.name,"nonzero":len(coded),"sha256":hashlib.sha256(wire).hexdigest()}


def main(path,receipt,dest,prime):
    dest.mkdir(parents=True,exist_ok=True)
    raw=path.read_bytes()
    h=hashlib.sha256(raw).hexdigest()
    assert h==json.loads(receipt.read_bytes())["operator_sha256"]
    opt=json.loads(raw)
    terms=opt["coefficient_records"]
    rows,cols=opt["output_cokernel_coordinates"],len(opt["input_form_labels"])
    tags,G,reps,addr=sectors(terms,rows,cols)
    row_ids=sorted(k for k in tags if k<rows)
    wanted_rows={r:i for i,r in enumerate(row_ids)}
    assert (len(row_ids),cols,len(G),len(reps))==(120,36,16,16)
    d=lcm(*(x[-1] for x in terms))
    assert d%prime
    assert sum(abs(a)*(d//b) for *_,a,b in terms)<2**62
    real=np.zeros((len(reps),len(G)*len(row_ids),len(G)*cols),dtype=np.int64)
    imag=np.zeros_like(real)
    loc=np.array([addr[i] for i in range(256)],dtype=np.int32)
    state=np.arange(256,dtype=np.int32)
    for r,c,w,a,b in terms:
        _,dst,phase=fock_action(w)
        qr,qri=loc[dst^tags[r]].T
        qc,qci=loc[state^tags[rows+c]].T
        assert np.array_equal(qr,qc)
        cells=(qr,len(G)*wanted_rows[r]+qri,len(G)*c+qci)
        value=a*(d//b)
        real[cells]+=value*phase[:,0]
        imag[cells]+=value*phase[:,1]
    root=next(x for x in range(1,prime) if x*x%prime==prime-1)
    cases=[]
    for k,rep in enumerate(reps):
        for name,x in (("plus",root),("minus",prime-root)):
            m=(real[k]%prime+x*(imag[k]%prime))%prime
            file=write_sparse(dest/f"c{k:02d}-{name}.u16c",m)
            cases.append({"coset":rep,"case":name,"i_root":x,"rows":m.shape[0],"columns":m.shape[1],**file})
    np.savez_compressed(dest/"integer-blocks.npz",real=real,imag=imag)
    job={
        "schema":"11d-strict-first-normal-exact-rank-sectors-v1","prime":prime,
        "input_operator_sha256":h,"input_receipt_sha256":hashlib.sha256(receipt.read_bytes()).hexdigest(),
        "row_coordinates_retained":row_ids,"zero_module_rows":rows-len(row_ids),
        "voltage_tags":tags,"voltage_subgroup":G,"coset_representatives":reps,
        "integral_scaling_common_denominator":d,
        "case_files":cases,
    }
    (dest/"manifest.json").write_text(json.dumps(job,indent=2,sort_keys=True)+"\n")
    print(len(cases),real.shape, sum(x["nonzero"] for x in cases),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("operator","receipt","dest"):
        p.add_argument(k,type=Path)
    p.add_argument("--prime",type=int,default=257)
    a=p.parse_args()
    main(a.operator,a.receipt,a.dest,a.prime)
