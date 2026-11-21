#!/usr/bin/env python3
"""Direct full-PBW h10 higher-jet check for corrected-active source 32."""

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
from p06_grade20_q3_h3_selector_span import exterior_transform

ROOT=Path(__file__).resolve().parents[2]
D=ROOT/"docs/11d-offshell-work/P06"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


split_path=D/"actual-image-curvature-fourform-grade18-q3-20100-common-h6-split.bin"
assert sha(split_path)=="b64a0d7090a68cb99d49c24867ab595e4b8267f087fecef298323a4deecab3e2"
blob=split_path.read_bytes();assert blob[:8]==b"P06H18J1"
count=struct.unpack_from("<I",blob,8)[0];assert count==8656
assert len(blob)==12+12*count
split=dict(struct.unpack_from("<Iq",blob,12+12*i) for i in range(count))
gamma=fock.GAMMA.read_bytes();assert gamma[:8]==b"SQPGATE1"
g=np.frombuffer(gamma,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
rotor=np.eye(32,dtype=np.int64)+g[0]@(g[1]+g[6])
unit=exterior_transform(split,rotor,16)
assert len(unit)==14708
states,starts,sizes,offsets,matrix=fock.load_pbw()
reverse={x:i for i,x in enumerate(states)}


def pbw_reverse(output):
    wanted={}
    for middle in range(65536):
        row=reverse[middle]
        v=0
        for j in range(sizes[row]):
            col=starts[row]+j
            if states[col]==output:
                raw=matrix[offsets[row]+j]
                assert raw%256==0
                v+=raw//256+(660 if row==col else 0)
        if v:wanted[middle]=v
    return wanted


rows=[]
for inp,out,radical in [(2452,1641,{35220:1}),(27031,5739,{27030:-2,59799:1})]:
    wanted=pbw_reverse(out)
    total=0;hits=0;mutation=None
    for mask,coefficient in unit.items():
        for state,rcoef in radical.items():
            step,middle=fock.direct_term_action(mask,state)
            if step and middle in wanted:
                delta=coefficient*rcoef*step*wanted[middle]
                total+=delta;hits+=1
                if mutation is None and delta:mutation={"mask":mask,"state":state,"one_record_doubling_delta":delta}
    assert mutation is not None
    rows.append({"input":inp,"output":out,"value":total,"contributing_terms":hits,
                 "pbw_reverse_support":len(wanted),"mutation":mutation})
assert [r["value"] for r in rows]==[-28723200,0]
receipt={
    "schema":"p06-grade10-h10-index32-original-forward-independent-v1",
    "passed":True,
    "scope":"Direct original Clifford monomial and unfiltered PBW replay of source index32's nonzero h10 higher jet, using archived grade18 q3/20100 filtered N6 split and forward H. This source coordinate is nonzero on the corrected post-h8 16D basis but was omitted from the stale h10 full38 target row. The other omitted coordinate22 and combined correction-clean h10 selector remain open.",
    "source_index":32,"split_terms":len(split),"unit_terms":len(unit),"rows":rows,
    "source_split_sha256":sha(split_path),"gamma_sha256":sha(fock.GAMMA),"pbw_sha256":sha(fock.PBW),
}
out=D/"actual-image-curvature-fourform-grade10-h10-index32-original-forward-independent-v1.json"
out.write_text(json.dumps(receipt,sort_keys=True,separators=(",",":"))+"\n")
print(out,sha(out))
