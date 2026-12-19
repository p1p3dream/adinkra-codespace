#!/usr/bin/env python3
"""Seal the strict three-form gauge identities and replay selected PBW cells."""
import argparse
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path
import struct

import numpy as np

from stage_dual_strict_threeform_gauge import packed_gamma, dual_lift

V,S=11,32
D4,D2,M=35960,496,41482


def reference_controls(data, matrix):
    sizes=struct.unpack_from("<3I",data,8)
    raw=packed_gamma()
    lifts=dual_lift(raw)
    assert data[20:20+len(raw)]==raw
    assert data[20+len(raw):20+len(raw)+len(lifts)]==lifts
    g=struct.unpack("384b",raw)
    records=iter(struct.iter_unpack("<6i",data[20+len(raw)+len(lifts):]))
    tables=[[next(records) for _ in range(n)] for n in sizes]
    assert next(records,None) is None

    def act(j,v):
        return (1 if v>0 else -1)*g[j*S+abs(v)-1]

    @lru_cache(None)
    def word(mask,s):
        dst=act(V,s+1)
        for a in reversed(range(V)):
            if mask&(1<<a):
                dst=(1 if a else -1)*act(a,dst)
        return abs(dst)-1,1 if dst>0 else -1

    cl={}
    for a in range(S):
        for b in range(S):
            q=[]
            for k in range(V):
                v=act(V,act(k,b+1))
                if abs(v)==a+1:
                    q.append((k,1 if v>0 else -1))
            cl[a,b]=q

    @lru_cache(None)
    def normal(ds):
        """Ordered word -> dictionary of (descending letters, multiset q)."""
        if not ds:
            return {((),()):1}
        a=ds[0]
        out={}
        def add(d,p,z):
            key=(d,p)
            out[key]=out.get(key,0)+z
        for (word,ps),x in normal(ds[1:]).items():
            for i,b in enumerate(word):
                sign=(-1)**i
                if a>b:
                    add(word[:i]+(a,)+word[i:],ps,x*sign)
                    break
                for k,q in cl[a,b]:
                    add(word[:i]+word[i+1:],tuple(sorted((*ps,k))),x*sign*q*(1 if a==b else 2))
                if a==b:
                    break
            else:
                add(word+(a,),ps,x*((-1)**len(word)))
        return {k:v for k,v in out.items() if v}

    p_masks=sorted(tuple(sorted(t,reverse=True)) for t in combinations(range(S),2))
    # Combinadic rank is increasing numerical mask order, not lex order.
    p_masks.sort(key=lambda w:sum(1<<j for j in w))
    p_pairs=sorted(combinations_with_replacement(range(V),2),key=lambda w:(w[1],w[0]))

    def check_cell(c,lane,at):
        if at<D4:
            # Only the lowest quadruple is selected in the control.
            assert at==0
            requested=((3,2,1,0),())
        elif at<D4+V*D2:
            p,k=divmod(at-D4,D2)
            requested=(p_masks[k],(p,))
        else:
            requested=((),p_pairs[at-D4-V*D2])
        z=0
        for source,terms in enumerate(tables):
            for i,k,l,v,p,x in terms:
                if c!=i:
                    continue
                for s in range(S):
                    if source==2:
                        d,sgn=word(k,s)
                        q=requested[1]
                        if lane in q:
                            short=list(q)
                            short.remove(lane)
                            z += x*11*sgn*normal((d,s)).get((requested[0],tuple(short)),0)
                        continue
                    index=2*((lane*V+v)*S+s)
                    shift,n=struct.unpack_from("bb",lifts,index)
                    f,sgn=word(l,s)
                    if source==1:
                        q=requested[1]
                        if p in q:
                            short=list(q)
                            short.remove(p)
                            z += x*n*sgn*normal((f,shift)).get((requested[0],tuple(short)),0)
                    else:
                        for e in range(S):
                            d,y=word(k,e)
                            z += x*n*sgn*y*normal((d,e,f,shift)).get(requested,0)
        assert z==int(matrix[c,lane,at]),(c,lane,at,z,int(matrix[c,lane,at]))
        return [c,lane,at,z]

    controls=[]
    for c in range(5):
        peak=int(np.argmax(np.abs(matrix[c])))
        controls.append(check_cell(c,*divmod(peak,M)))
    mid=np.argwhere(matrix[0,:,D4:D4+V*D2]!=0)[0].tolist()
    controls.append(check_cell(0,mid[0],D4+mid[1]))
    controls.append(check_cell(1,0,0))
    return controls


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path)
    s=p.parse_args()
    root=s.run
    spec=json.loads((root/"spec.json").read_bytes())
    inp=(root/"terms.bin").read_bytes()
    assert inp[:8]==b"FKDUA301" and sha256(inp).hexdigest()==spec["input_sha256"]
    rr=(root/"rows.bin").read_bytes()
    assert rr[:8]==b"FKDUROW1" and struct.unpack_from("<2I",rr,8)==(5,V*M)
    data=np.frombuffer(rr,dtype="<i8",offset=16).reshape(5,V,M)
    normal=(root/"normal.txt").read_bytes()
    for mode in ("replay","memcheck","racecheck","synccheck"):
        assert (root/f"{mode}.txt").read_bytes()==normal
    assert normal!=(root/"mutation.txt").read_bytes()
    for mode in ("memcheck","synccheck"):
        assert "ERROR SUMMARY: 0 errors" in (root/f"{mode}.log").read_text()
    assert "0 hazards displayed (0 errors, 0 warnings)" in (root/"racecheck.log").read_text()
    text=normal.decode().splitlines()
    assert int(text[0])==V*M
    gram=[list(map(int,row.split())) for row in text[3:]]
    counts=[int(np.count_nonzero(x)) for x in data]
    maximum=[int(np.max(np.abs(x))) for x in data]
    assert list(map(int,text[1].split()))==maximum and list(map(int,text[2].split()))==counts
    assert counts==[443]*5
    flat=data.reshape(5,V*M)
    mins=np.flatnonzero(flat.any(axis=0))
    assert [[sum(int(flat[i,k])*int(flat[j,k]) for k in mins)
             for j in range(5)] for i in range(5)]==gram
    assert gram[-1][-1]>0
    assert all(g[-1]%gram[-1][-1]==0 for g in gram)
    ratios=[g[-1]//gram[-1][-1] for g in gram]
    assert ratios==[9216,-171584,-6048,-90992,1]
    assert np.array_equal(flat,np.array(ratios,dtype=np.int64)[:,None]*flat[4,:])
    controls=reference_controls(inp,data)
    print(json.dumps({"schema":"11d-dual-typed-weight5-fourform-strict-potentials-v1",
        "input_sha256":spec["input_sha256"],"unpacked_device_rows_sha256":sha256(rr).hexdigest(),
        "gauge_and_dictionary_reference":[spec["fourform_gauge_receipt"],spec["typing_dictionary_sha256"]],
        "ordered_D_reference_controls":controls,"rows_per_potential":V*M,
        "gauge_composition_rank":1,"independent_curvature_lines":4,
        "add_to_each_potential_the_exact_potential_multiples":[-c for c in ratios[:4]],
        "strict_shifted_potential_gauge_rank":0,
        "scope":"Typed Lorentz-equivariant charged-spinor argument. All momentum and PBW coefficients at component 012 were tested, so covariance of the three-form tensors gives the full strict gauge identity. No physical normalization or Euler cohomology claim.",
    },indent=2))


if __name__=="__main__":
    main()
