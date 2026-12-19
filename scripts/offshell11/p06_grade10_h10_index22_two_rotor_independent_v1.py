#!/usr/bin/env python3
"""Independent Python rotor-adjoint and direct Clifford audit of index22."""

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_first_hook_common_jets import transform
from p06_grade14_h8_q1_dual_target_probe import allowed_masks

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"docs/11d-offshell-work/P06"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path,magic):
    blob=path.read_bytes();assert blob[:8]==magic
    n=struct.unpack_from("<I",blob,8)[0]
    assert len(blob)==12+12*n
    return dict(struct.unpack_from("<Iq",blob,12+12*i) for i in range(n))


producer_path=D/"actual-image-curvature-fourform-grade10-h10-missing-index22-two-row-dual-v1.json"
assert sha(producer_path)=="bbdf6c52bef57ae1927a680c7b0797cfa3e17164a05aab52f668171566a4ffd1"
producer=json.loads(producer_path.read_text());assert producer["passed"]
for p,h in producer["input_sha256"].items():assert sha(ROOT/p)==h
split_num=D/"actual-image-curvature-fourform-grade10-h10-index22-n6-split-numerator-v1.bin"
numerator=load(split_num,b"P06F14O1")
assert len(numerator)==84764 and all(v%2==0 for v in numerator.values())
split={m:v//2 for m,v in numerator.items()}
assert all((m&65535).bit_count()==6 for m in split)
gamma=fock.GAMMA.read_bytes();g=np.frombuffer(gamma,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
H=np.eye(32,dtype=np.int64)+g[0]@(g[1]+g[6])
HT=H.T
opts={i:[(j,int(HT[j,i])) for j in range(32) if HT[j,i]] for i in range(32)}
assert all(len(x)==2 for x in opts.values())
states,starts,sizes,offsets,matrix=fock.load_pbw()
reverse={}
for out in (1641,5739):reverse[out]=[]
for i,middle in enumerate(states):
    for j in range(sizes[i]):
        col=starts[i]+j
        out=states[col]
        if out not in reverse:continue
        raw=matrix[offsets[i]+j];assert raw%256==0
        q=raw//256+(660 if col==i else 0)
        if q:reverse[out].append((middle,q))

rows=[]
for inp,out in ((2452,1641),(27031,5739)):
    functional=defaultdict(int)
    for state,rcoef in right_q.right_charge_input(inp).items():
        for middle,fcoef in reverse[out]:
            for mask in allowed_masks(state,middle,12):
                step,target=fock.direct_term_action(mask,state)
                if step and target==middle:
                    functional[mask]+=rcoef*fcoef*step
    functional={m:v for m,v in functional.items() if v}
    unit_path=D/f"actual-image-curvature-fourform-grade10-h10-index22-{inp}-{out}-unit-dual-v1.bin"
    assert functional==load(unit_path,b"P06F14I1")
    full=transform(functional,opts)
    dual={m:v for m,v in full.items() if (m&65535).bit_count()==6}
    archived=load(D/f"actual-image-curvature-fourform-grade10-h10-index22-{inp}-{out}-split-dual-v1.bin",b"P06F14O1")
    assert dual==archived
    dot=sum(v*dual.get(m,0) for m,v in split.items())
    assert dot%64==0
    value=dot//64
    assert value==next(x["raw_target_value"] for x in producer["rows"] if x["input"]==inp)
    rows.append({"input":inp,"output":out,"unit_dual_support":len(functional),
                 "split_dual_support":len(dual),"direct_clifford_value":value})
    print(inp,out,value,flush=True)
assert [x["direct_clifford_value"] for x in rows]==[-86169600,0]
result={
    "schema":"p06-grade10-h10-index22-two-rotor-independent-v1",
    "passed":True,
    "scope":"Independent direct Clifford PBW unit functional and gamma-derived forward-transpose exterior transform agree bytewise with both producer dual payloads; contraction with archived exact common-A-prime N6 split numerator /2 and unit normalization /64 gives nonzero omitted h10 index22 first row. Full formal-to-split C++ numerator is hash-bound, with its inverse-rotor source provenance in producer; this is a two-stage physical target audit, not a complete selector gate.",
    "source_index":22,"source_split_support":len(split),"rows":rows,
    "source_split_sha256":sha(split_num),"gamma_sha256":sha(fock.GAMMA),"pbw_sha256":sha(fock.PBW),
    "producer_sha256":sha(producer_path),
}
out=D/"actual-image-curvature-fourform-grade10-h10-index22-two-rotor-independent-v1.json"
out.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
print(out,sha(out))
