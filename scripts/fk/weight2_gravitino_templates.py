#!/usr/bin/env python3
"""Generate only vector tensor contraction records for the complete local gravitino test."""
import argparse
import hashlib
import json
import struct
from collections import Counter
from itertools import combinations, product
from pathlib import Path

from seal_vector_hook_fourform_gate import packed_gamma
from weight5_fourform_templates import EDGES, eta, parity


def patterns(kind):
    for k in ((0,3,4,7,8,11) if kind == 0 else (1,)):
        for l in range(12):
            for edges in product(range(min(k,l)+1),*[range(2)]*5):
                if tuple(sum(n for n,edge in zip(edges,EDGES) if j in edge)
                         for j in range(4)) == (k,l,1,1):
                    yield k,l,edges


def records(a,kind,edges):
    kl,kh,ka,lh,la,ha=edges
    entries=Counter()
    for v in ((a,) if ha else range(11)):
        for common in combinations(range(11),kl):
            k=list(common)+([v] if kh else [])+([a] if ka else [])
            l=list(common)+([v] if lh else [])+([a] if la else [])
            if len(set(k))!=len(k) or len(set(l))!=len(l):
                continue
            sign=parity(k)*parity(l)*(-1 if 0 in common else 1)
            if ha:
                sign*=eta(v)
            entries[sum(1<<i for i in k),sum(1<<i for i in l),v,
                    11 if kind==0 else k[0]]+=sign
    return [(*key,value) for key,value in sorted(entries.items()) if value]


def generate(path):
    cases,tensors=[],[]
    for kind in (0,1,2):
        for k,l,edges in (patterns(kind) if kind!=2 else [(0,1,())]):
            offsets=[len(tensors)]
            for a in (0,1):
                tensors.extend(records(a,kind,edges) if kind!=2 else [(0,1<<a,11,11,1)])
                offsets.append(len(tensors))
            cases.append(dict(kind=kind,k=k,l=l,edges=edges,offsets=offsets))
    assert [sum(c["kind"]==k for c in cases) for k in range(3)]==[26,4,1]
    blob=struct.pack("<2i",len(cases),len(tensors))+packed_gamma()
    blob+=b"".join(struct.pack("<4i",c["kind"],*c["offsets"]) for c in cases)
    blob+=b"".join(struct.pack("<5i",*record) for record in tensors)
    path.write_bytes(blob)
    print(json.dumps(dict(cases=cases,records=len(tensors),sha256=hashlib.sha256(blob).hexdigest()),
                     indent=2,sort_keys=True))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    generate(parser.parse_args().output)
