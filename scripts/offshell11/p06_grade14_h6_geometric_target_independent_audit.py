#!/usr/bin/env python3
"""Independent full rotor and selected-row audit for grade14 geometric h6."""
import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import p06_grade24_h3_f1_probe as pbwlib
from p06_grade14_h4_three_source_independent_audit import right_charge, word_action, load

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
PRIMARY=P06/"actual-image-curvature-fourform-grade14-h6-geometric-target-preflight.json"
JETS=P06/"actual-image-curvature-fourform-grade14-h6-geometric-jets.json"
OPTIONS=P06/"actual-image-curvature-fourform-grade14-h6-forward-options.bin"
OUT=P06/"actual-image-curvature-fourform-grade14-h6-geometric-target-independent-audit.json"


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def inversion(items):
    return -1 if sum(a>b for i,a in enumerate(items) for b in items[i+1:])&1 else 1


def rotor(source,options):
    result=defaultdict(int)
    for mask,value in source.items():
        old=[i for i in range(32) if mask>>i&1]
        for choices in itertools.product((0,1),repeat=len(old)):
            selected=[options[a][b] for a,b in zip(old,choices)]
            indices=[x[0] for x in selected]
            if len(indices)!=len(set(indices)):continue
            target=sum(1<<i for i in indices)
            coeff=value*inversion(indices)
            for _,factor in selected:coeff*=factor
            result[target]+=coeff
    return {m:v for m,v in result.items() if v}


def main():
    primary=json.loads(PRIMARY.read_text());jets=json.loads(JETS.read_text())
    assert primary["passed"] and jets["passed"]
    for name,digest in primary["input_sha256"].items():assert sha(ROOT/name)==digest
    opts=struct.unpack("<128i",OPTIONS.read_bytes())
    options=[[(opts[4*i],opts[4*i+1]),(opts[4*i+2],opts[4*i+3])] for i in range(32)]
    assert all(0<=a<16 and 16<=b<32 for (a,_),(b,_) in options)
    pbw=pbwlib.load_pbw();states,starts,sizes,offsets,matrix=pbw
    outputs={row["output"] for entry in primary["entries"] for row in entry["rows"]}
    f_rows={out:{} for out in outputs}
    for index,state in enumerate(states):
        for j in range(sizes[index]):
            pos=starts[index]+j;out=states[pos]
            if out not in f_rows:continue
            raw=matrix[offsets[index]+j];assert raw%256==0
            coeff=raw//256+(660 if index==pos else 0)
            if coeff:f_rows[out][state]=coeff
    assert all(len(x)==2 for x in f_rows.values())
    result=[]
    for entry in primary["entries"]:
        jet=next(e for e in jets["entries"] if e["name"]==entry["name"])
        split=load(ROOT/jet["payload"],b"P06H14J1")
        numerator_path=P06/f"actual-image-curvature-fourform-grade14-{entry['name']}-h6-forward-numerator.bin"
        numerator=load(numerator_path,b"P06F14O1")
        assert sha(numerator_path)==entry["numerator_sha256"]
        assert numerator==rotor(split,options)
        scale=entry["forward_integer_scale"]
        assert all(v%scale==0 for v in numerator.values())
        unit={m:v//scale for m,v in numerator.items()}
        assert len(unit)==entry["unit_terms"]
        values=[]
        for row in entry["rows"]:
            inp,out=row["input"],row["output"]
            total=0
            for mask,coeff in unit.items():
                for state,rcoef in right_charge(inp).items():
                    factor,target=word_action(mask,state)
                    if factor and target in f_rows[out]:
                        total+=coeff*rcoef*factor*f_rows[out][target]
            assert total==row["value"]
            values.append(total)
        result.append({"name":entry["name"],"split_terms":len(split),
                       "unit_terms":len(unit),"forward_scale":scale,"rows":values})
    output={"schema":"p06-grade14-h6-geometric-target-independent-audit-v1",
            "passed":True,"primary_sha256":sha(PRIMARY),"entries":result,
            "scope":"Independent full exterior rotor and literal Clifford/right-Q/archived Fhat selected-row replay of three small geometric h6 targets. q2 h6 hooks and h5 correction remain open."}
    OUT.write_text(json.dumps(output,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
