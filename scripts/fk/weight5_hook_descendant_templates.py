#!/usr/bin/env python3
"""Feed the sealed weight-5 sketch binary literal X-hook compositions."""
import argparse
import hashlib
import json
import struct
from collections import Counter
from math import lcm
from pathlib import Path

from seal_vector_hook_fourform_gate import packed_gamma
from weight5_fourform_templates import eta, patterns, template

HOOK_IDS = [0, 9, 14, 25]


def ins(mask, i):
    return (-1)**((mask >> (i + 1)).bit_count())


def project(raw, degree, mutate=False):
    # Input coefficients contract against Y_J^v. Expand the exact
    # trace/exterior projection into coefficients of that same Y.
    scale = lcm(degree + 1, 12 - degree)
    output = Counter()
    for k, j, v, p, c in raw:
        output[k, j, v, p] += scale*c
        if j & (1 << v):
            u = j ^ (1 << v)
            for w in range(11):
                if not u & (1 << w):
                    output[k,u | (1 << w), w,p] -= (
                        scale//(12-degree)*c*ins(u,v)*ins(u,w))
        else:
            u = j | (1 << v)
            for w in range(11):
                if u & (1 << w):
                    b = u ^ (1 << w)
                    output[k,b,w,p] -= (
                        scale//(degree+1)*c*eta(v)*ins(j,v)*eta(w)*ins(b,w)
                        * (-1 if mutate else 1))
    terms = []
    for x, c in sorted(output.items()):
        while c:
            step = max(-6, min(6, c))
            terms.append((*x, step))
            c -= step
    return terms


def generate(path, mutate=False):
    pats = list(patterns(0)) + list(patterns(1)) + [(3, 0, ())]
    assert len(pats) == 57
    terms, cases = [], []
    for i, (k, l, edges) in enumerate(pats):
        offsets = [len(terms)]
        for omit in range(4):
            if i in HOOK_IDS:
                assert k in (0,3,4,7) and l in (2,5)
                a = tuple(v for v in range(4) if v != omit)
                terms.extend(project(template(a,0,edges),l,mutate and i==0))
            offsets.append(len(terms))
        cases.append([0 if i<51 else 1 if i<56 else 2, *offsets])
    assert len(terms)<100000
    packed = struct.pack("<2i", len(cases), len(terms)) + packed_gamma()
    packed += b"".join(struct.pack("<6i", *c) for c in cases)
    packed += b"".join(struct.pack("<5i", *t) for t in terms)
    path.write_bytes(packed)
    print(json.dumps({
        "record_count": len(terms),
        "hook_case_ids": HOOK_IDS,
        "case_record_counts": [c[-1]-c[1] for c in cases],
        "projector_mutation": mutate,
        "packed_sha256": hashlib.sha256(packed).hexdigest()
    }, sort_keys=True, indent=2))


if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("output",type=Path)
    parser.add_argument("--wrong-exterior-sign",action="store_true")
    args=parser.parse_args()
    generate(args.output,args.wrong_exterior_sign)
