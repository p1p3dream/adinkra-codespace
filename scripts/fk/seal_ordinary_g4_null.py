#!/usr/bin/env python3
"""Seal the full null H-block strict four-form evaluation of this candidate."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from math import gcd, lcm, prod
from pathlib import Path
import struct


def main():
    p = ArgumentParser(description=__doc__)
    for k in ("plan", "normal", "mutation", "tables", "source_seal", "out"):
        p.add_argument(k, type=Path)
    p.add_argument("--raw-root", required=True, type=Path)
    a = p.parse_args()
    paths = [a.plan,a.normal,a.mutation,a.tables,a.source_seal]
    raw = [x.read_bytes() for x in paths]
    digest = {f.name:sha256(b).hexdigest() for f,b in zip(paths,raw)}
    seal = json.loads(raw[4])
    assert seal["normalized_clifford_table_sha256"] == digest[a.tables.name]
    for s in seal["verified_sources"]:
        source = a.raw_root/f"exact-source-column-{s['column']:02}.bin"
        assert source.stat().st_size == 23*s["terms"]
        h = sha256()
        with source.open("rb") as inp:
            for chunk in iter(lambda: inp.read(1 << 20), b""):
                h.update(chunk)
        assert h.hexdigest() == s["raw_sha256"]
    lines = [list(map(int,z.split())) for z in raw[0].decode().splitlines()]
    plan = defaultdict(list)
    all_words = set()
    for n,*row in lines:
        word = tuple(row[:n])
        m,r,u,i,v = row[n:]
        assert m.bit_count() in [1,3] and u>0 and v>0
        plan[word].append((m,Fraction(r,u),Fraction(i,v)))
        all_words.update(word[:j] for j in range(len(word)+1))
    # Lexical prefix order is preorder DFS since child roots are ordered.
    nodes = sorted(all_words)
    denom = lcm(*(z.denominator for l in plan.values() for _,x,y in l for z in [x,y]))
    f, mut = ([json.loads(s) for s in blob.splitlines()] for blob in raw[1:3])
    expected = [1073741783,1073741723,1073741719]
    assert [x["prime"] for x in f] == [x["prime"] for x in mut] == expected
    assert gcd(denom,prod(expected))==1
    assert raw[3][:8] == b"X5EXACT1"
    table = iter(struct.iter_unpack("<I",raw[3][8:]))
    bsigns = None
    for p0 in expected:
        assert next(table)[0] == p0
        for _ in range(32*32*2):
            next(table)
        signs = []
        for d in range(32):
            for e in range(32):
                r1,i1=next(table)[0],next(table)[0]
                for _ in range(20):
                    next(table)
                assert r1==0
                if d<16 and e==15-d:
                    assert i1 in (1,p0-1)
                    signs.append(1 if i1==1 else -1)
                else:
                    assert i1==0
        assert bsigns in (None,signs)
        bsigns=signs
    assert next(table,None) is None
    bound = None
    for q,m in zip(f,mut):
        p0 = q["prime"]
        for x in (q,m):
            assert x["source_p0_squared_terms"]==90090 and x["nodes"]==len(nodes) and x["routes"]==len(lines)
            assert not x["errors"] and len(x["node_L1_DFS"]) == len(nodes)
            assert x["raw_L1"]<=x["max_exact_node_lifting_bound"]<p0/2
        assert q["G4_degrees_15_13_11"] == [0,0,0] and q["witness"]==[0,0,0]
        assert m["G4_degrees_15_13_11"] == [19008,0,0]
        assert q["node_L1_DFS"]==m["node_L1_DFS"]
        # A single Weyl generator has 1 wedge + at most 1 unit
        # contraction. Three ordered generators have l1 <= 8;
        # their Weyl antisymmetrization subtracts <= 3*2 more.
        current = sum(n*sum((abs(x)+abs(y))*denom*(14 if w.bit_count()==3 else 2)
                           for w,x,y in plan.get(key,[])) for key,n in zip(nodes,q["node_L1_DFS"]))
        assert int(current) == current and current<prod(expected)
        assert bound in (None,int(current))
        bound = int(current)
    result = {
        "schema":"11d-literal-ordinary-G4-H-block-null-characteristic-zero-v1",
        "normalized_null_momentum_B5":[1]+[0]*10,
        "input_sha256":digest,
        "integer_numerator_bound":str(bound),
        "coefficient_denominator":denom,
        "prime_product":str(prod(expected)),
        "readout_routes":len(lines),"lowering_nodes":len(nodes),
        "proved_zero_on_reference_null_G4_highest_row":True,
        "why_this_is_the_full_null_curvature":"At fixed null p, p-wedge-A3 is determined by the restriction of A3 to ker p. Evaluation with one p-dual vector leaves the exterior cube of transverse directions. Spin(9,C) spans the transverse exterior cube; null translations shear each transverse vector by any multiple of p-sharp, generating the additional p-sharp wedge transverse exterior square. Covariance hence exhausts the full fixed-null probe space.",
        "scope":"Strict H-block only, same authenticated six-column candidate. No independent scale response, off-shell statement, gauge kernel completion, or projected gravitino result.",
    }
    with a.out.open("x") as out:
        json.dump(result,out,indent=2,sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
