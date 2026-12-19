#!/usr/bin/env python3
"""Package all five closed-curvature potential representatives on the typed K."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import struct

from seal_vector_hook_fourform_gate import packed_gamma
from weight5_fourform_templates import patterns, template

V,S=11,32
COLUMNS=[0,3,4,6,51,53,54,56]


def dual_lift(raw):
    gamma=struct.unpack("384b",raw)
    def act(a,x):
        return (1 if x>0 else -1)*gamma[a*S+abs(x)-1]
    out=[]
    for b in range(V):
        for v in range(V):
            for s in range(S):
                inverse=(1 if b else -1)*act(b,act(v,s+1))
                k=-(1 if inverse>0 else -1)
                if b==v:
                    assert inverse==s+1
                    k+=11
                out.append((abs(inverse)-1,k))
    return b"".join(struct.pack("bb",*x) for x in out)


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("fourform_receipt",type=Path)
    a.add_argument("typed_dictionary",type=Path)
    a.add_argument("output",type=Path)
    s=a.parse_args()
    raw=s.fourform_receipt.read_bytes()
    d=s.typed_dictionary.read_bytes()
    g=packed_gamma()
    assert json.loads(d)["clifford_payload_sha256"]==sha256(g).hexdigest()
    receipt=json.loads(raw)
    spans=receipt["primitive_independent_curvature_representatives"]+[receipt["identically_zero_curvature_potential_line"]]
    assert len(spans)==5
    cases=[(a,k,l,e) for a in (0,1) for k,l,e in patterns(a)]
    cases.append((2,3,0,()))
    assert len(cases)==57
    output=(0,1,2)
    records=[[],[],[]]
    for i,row in enumerate(spans):
        for c,mul in zip(COLUMNS,row):
            if not mul:
                continue
            kind,_,_,edges=cases[c]
            terms=template(output,kind,edges) if kind!=2 else [(sum(1<<v for v in output),0,11,11,1)]
            records[kind].extend((i,k,l,v,p,mul*z) for k,l,v,p,z in terms)
    encoded=b"FKDUA301"+struct.pack("<3I",*map(len,records))+g+dual_lift(g)
    encoded+=b"".join(struct.pack("<6i",*t) for terms in records for t in terms)
    s.output.write_bytes(encoded)
    print(json.dumps({"schema":"11d-dual-typed-strict-threeform-gauge-input-v1",
        "input_sha256":sha256(encoded).hexdigest(),"fourform_gauge_receipt":sha256(raw).hexdigest(),
        "typing_dictionary_sha256":sha256(d).hexdigest(),
        "columns_in_legacy_template":COLUMNS,"five_potential_columns":spans,"target_component":output,
        "counts":list(map(len,records)),"all_formal_rows_per_column":11*(35960+11*496+66),
        "gauge_scale":"11 K; scalar input variation +p_b; q=i*p/2 and legacy scalar potential normalization",
    },indent=2))


if __name__=="__main__":
    main()
