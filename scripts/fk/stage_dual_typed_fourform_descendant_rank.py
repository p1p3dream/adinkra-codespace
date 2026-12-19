#!/usr/bin/env python3
"""Literal exterior D^4 coefficients of the typed H-only fourform candidates.

A pinned descendant identity must hold on these independent free inputs.
Only the leading H D^3 potential contributes to q D^4 H. The scalar
potential is checked in the separate H=0 slice of the Rust rank test.
"""
import argparse
from hashlib import sha256
from itertools import combinations
from functools import lru_cache
import json
from pathlib import Path
import random
import struct

from seal_vector_hook_fourform_gate import packed_gamma
from weight5_fourform_templates import patterns, template

S, V = 32, 11
COLUMNS=[0,3,4,6,51,53,54,56]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("certificate",type=Path)
    ap.add_argument("output",type=Path)
    args=ap.parse_args()
    cert=args.certificate.read_bytes()
    candidates=json.loads(cert)["primitive_independent_curvature_representatives"]
    assert len(candidates)==4 and [x[-1] for x in candidates]==[0,0,0,1440]
    base=packed_gamma()
    gamma=struct.unpack("384b",base)

    def act(a,x):
        return (1 if x>0 else -1)*gamma[a*S+abs(x)-1]

    @lru_cache(None)
    def word(mask,j):
        x=act(V,j+1)
        for a in reversed(range(V)):
            if mask & (1<<a):
                x=(1 if a else -1)*act(a,x)
        return x

    def conjugated_upper(a,x):
        return act(V,act(a,-act(V,x)))

    cases=list(patterns(0))
    all_forms=list(combinations(range(V),3))
    out_forms={form:j for j,form in enumerate(combinations(range(V),4))}
    cache={}
    for j in COLUMNS[:4]:
        _,_,edges=cases[j]
        cache[j]=[template(form,0,edges) for form in all_forms]

    def evaluate(c, v, spin, ds, axis):
        # Lift one unit free spatial H in the actual dual gamma trace.
        time=-conjugated_upper(0,conjugated_upper(v,spin+1))
        source={0:time,v:spin+1}
        lookup=set(ds)
        rows={}
        raw_potential={}
        for j,h in enumerate(all_forms):
            wedge_sign=(-1)**sum(b<axis for b in h)
            target=out_forms.get(tuple(sorted((axis,*h))))
            for column,factor in zip(COLUMNS[:4],c[:4]):
                if not factor:
                    continue
                for k,l,hv,unused,n in cache[column][j]:
                    if hv not in source:
                        continue
                    hs=source[hv]
                    ff=word(l,abs(hs)-1)
                    f=abs(ff)-1
                    if f not in lookup:
                        continue
                    for e in ds:
                        if f==e:
                            continue
                        gg=word(k,e)
                        g=abs(gg)-1
                        if g not in lookup or g==f or g==e:
                            continue
                        d=next(iter(lookup-{f,e,g}))
                        dword=[d,g,e,f]
                        sign=(-1)**sum(dword[x]<dword[y] for x in range(4) for y in range(x+1,4))
                        z=factor*n*sign*(1 if ff*gg*hs>0 else -1)
                        raw=32*j+d
                        raw_potential[raw]=raw_potential.get(raw,0)+z
                        if target is not None:
                            row=330*d+target
                            rows[row]=rows.get(row,0)+wedge_sign*z
        return ([(k,z) for k,z in sorted(rows.items()) if z],
                [(k,z) for k,z in sorted(raw_potential.items()) if z])

    gr=random.Random(0x7614)
    labels=[(1,0,[23,16,3,0],0),(1,7,[16,3,1,0],0),(3,7,[20,16,3,0],0)]
    labels.extend((gr.randrange(1,V),gr.randrange(S),sorted(gr.sample(range(S),4),reverse=True),gr.randrange(V)) for _ in range(13))
    outputs=[]
    for v,spin,ds,axis in labels:
        rows=[evaluate(c,v,spin,ds,axis) for c in candidates[:3]]
        fourth=evaluate(candidates[3],v,spin,ds,axis)
        outputs.append({"free_spatial_H":[v,spin],"descending_D4":ds,"momentum_axis":axis,
                        "raw_lower_DF_columns":[x[0] for x in rows],
                        "raw_lower_DA_columns":[x[1] for x in rows],
                        "fourth_raw_lower_DA_column":fourth[1]})
    args.output.write_text(json.dumps({
        "schema":"11d-dual-typed-fourform-raw-descendant-rank-input-v1",
        "source_gauge_receipt_sha256":sha256(cert).hexdigest(),
        "gamma_payload_sha256":sha256(base).hexdigest(),
        "retained_potential_columns":COLUMNS,
        "candidate_basis":candidates,
        "formal_momentum_scale":"common factor q/p omitted",
        "data":outputs},indent=2)+"\n")
    print("H formal coefficients",len(outputs),[sum(len(x) for x in o["raw_lower_DF_columns"]) for o in outputs])


if __name__=="__main__":
    main()
