#!/usr/bin/env python3
"""Independent direct Lefschetz reconstruction of grade14 h6 geometric jets."""
import hashlib
import json
import math
import struct
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=P06/"actual-image-curvature-fourform-grade14-h6-geometric-jets.json"
OUT=P06/"actual-image-curvature-fourform-grade14-h6-geometric-independent-audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    raw=path.read_bytes();assert raw[:8]==b"P06H14J1"
    n=struct.unpack_from("<I",raw,8)[0];assert len(raw)==12+12*n
    return dict(struct.unpack_from("<Iq",raw,12+12*i) for i in range(n))


def wedge_pair(mask,i):
    a,b=i,31-i
    pair=(1<<a)|(1<<b)
    if mask&pair:return None
    old=[j for j in range(32) if mask>>j&1]
    word=[a,b]+old
    inversions=sum(x>y for k,x in enumerate(word) for y in word[k+1:])
    return mask|pair,(-1 if inversions&1 else 1)


def lefschetz(seed,power):
    state=seed
    for divisor in range(1,power+1):
        out=defaultdict(int)
        for i in range(16):
            sign=-1 if (i&21).bit_count()&1 else 1
            for mask,value in state.items():
                hit=wedge_pair(mask,i)
                if hit is None:continue
                target,parity=hit
                out[target]+=sign*parity*value
        assert all(v%divisor==0 for v in out.values())
        state={m:v//divisor for m,v in out.items() if v}
    return state


def main():
    primary=json.loads(PRIMARY.read_text());assert primary["passed"]
    for name,digest in primary["input_sha256"].items():assert sha(ROOT/name)==digest
    seed={(1<<30)|(1<<31):-16}
    summary=[]
    for entry in primary["entries"]:
        path=ROOT/entry["payload"]
        assert sha(path)==entry["payload_sha256"]
        payload=load(path)
        power={"q4-theta22-00010":4,"q6-theta26-00010":2,
               "q8-theta30-00010":0}[entry["name"]]
        direct=lefschetz(seed,power)
        assert all(v%2==0 for v in direct.values())
        scale=entry["physical_to_GPU_map_scale"]
        expected={m:scale*(v//2) for m,v in direct.items()}
        assert payload==expected
        assert len(payload)==entry["terms"]
        assert all(m.bit_count()==entry["formal_degree"] and
                   (m&65535).bit_count()==entry["radical_degree"] for m in payload)
        assert entry["height"]==entry["radical_degree"]+2*entry["s_order"]==6
        summary.append({"name":entry["name"],"power":power,"terms":len(payload),
                        "normalization":scale,"first_cell":list(min(payload.items()))})
    assert [x["terms"] for x in summary]==[1001,91,1]
    receipt={"schema":"p06-grade14-h6-geometric-independent-audit-v1",
             "passed":True,"primary_sha256":sha(PRIMARY),"entries":summary,
             "scope":"Independent direct Lefschetz wedge/factorial and common-parameter 1/2 reconstruction of every saved h6 geometric split cell. The relative GPU map scales are verified against payloads, not independently rederived from full cyclic source streams. No selector claim."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
