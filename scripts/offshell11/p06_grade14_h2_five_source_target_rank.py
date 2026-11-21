#!/usr/bin/env python3
"""Exact common-parameter h2 target rank for five grade-14 hook channels."""
from __future__ import annotations

import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_first_hook_common_jets import transform
from p06_grade18_geometric_stream_rank import rref
from p06_grade20_q3_h3_selector_span import exterior_transform

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
JETS = P06 / "actual-image-curvature-fourform-grade14-first-hook-common-jets.json"
OLD_JETS = P06 / "actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json"
OLD_GEO = P06 / "actual-image-curvature-fourform-grade18-geometric-common-parameter-jets.json"
FULL = P06 / "actual-image-curvature-fourform-grade14-full20-rank.json"
H0 = P06 / "actual-image-curvature-fourform-grade14-q5-h0-selector-gate.json"
OUT = P06 / "actual-image-curvature-fourform-grade14-h2-five-source-target-rank.json"
ROWS = ((54817,26898),(6169,5739),(46241,27058),(32389,26886),(32389,28566))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path, magic: bytes) -> dict[int,int]:
    b = path.read_bytes()
    assert b[:8] == magic
    n = struct.unpack_from("<I",b,8)[0]
    assert len(b) == 12 + 12*n
    return dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))


def image(prepared, inp, pbw, inverse):
    after = {}
    for state, factor in right_q.right_charge_input(inp).items():
        for target, value in fock.source_action(state, prepared).items():
            after[target] = after.get(target, 0) + factor*value
    after = {k:v for k,v in after.items() if v}
    result, checks = right_q.left_f_after_t(after, pbw, inverse)
    return result, len(after), checks


def determinant(rows):
    from fractions import Fraction
    m = [[Fraction(v) for v in row] for row in rows]
    n = len(m); value = Fraction(1)
    for i in range(n):
        pivot = next((j for j in range(i,n) if m[j][i]),None)
        assert pivot is not None
        if pivot != i:
            m[i],m[pivot] = m[pivot],m[i]
            value = -value
        factor = m[i][i]; value *= factor
        for j in range(i+1,n):
            c = m[j][i]/factor
            if c:
                m[j] = [x-c*y for x,y in zip(m[j],m[i])]
    assert value.denominator == 1
    return value.numerator


def main():
    jets = json.loads(JETS.read_text())
    old = json.loads(OLD_JETS.read_text())
    old_geo = json.loads(OLD_GEO.read_text())
    full = json.loads(FULL.read_text())
    assert jets["passed"] and old["passed"] and old_geo["passed"] and full["passed"]
    assert json.loads(H0.read_text())["passed"]
    gb = fock.GAMMA.read_bytes()
    assert gb[:8] == b"SQPGATE1"
    gamma = np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward = np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    opts = {i:[(j,int(forward[j,i])) for j in range(32) if forward[j,i]] for i in range(32)}
    prepared=[]; sources=[]
    for entry in jets["entries"][1:]:
        block = next(x for x in entry["blocks"] if x["height"] == 2)
        assert block["N"] == 2 and block["s_order"] == 0
        path = ROOT/block["payload"]
        assert sha(path) == block["payload_sha256"]
        split = load(path,b"P06H14J1")
        numerator = transform(split,opts)
        prepared.append(fock.terms(sorted(numerator.items())))
        sources.append({"name":entry["name"],"split_terms":len(split),"unit_numerator_terms":len(numerator),
                        "unit_numerator_over_actual_source":entry["rotor_integer_scale"],"split_payload_sha256":sha(path)})
    old_hook = next(x for x in old["entries"] if x["label"] == "q4-20010")
    block = next(x for x in old_hook["blocks"] if x["height"] == 0)
    assert block["N"] == 0 and block["s_order"] == 0
    path = ROOT/block["split_payload"]
    assert sha(path) == block["split_payload_sha256"]
    split = load(path,b"P06H18J1")
    unit = exterior_transform(split,forward,8)
    prepared.append(fock.terms(sorted(unit.items())))
    sources.append({"name":"q6-theta26-20010-s1","split_terms":len(split),"unit_terms":len(unit),
                    "unit_numerator_over_actual_source":1,"split_payload_sha256":sha(path),
                    "height_shift":"grade18 q4 h0 multiplied by s becomes grade14 q6 h2"})
    assert [x["name"] for x in sources] == [
        "q4-theta22-20010-copy1","q4-theta22-20010-copy2","q4-theta22-20010-copy3",
        "q4-theta22-30100","q6-theta26-20010-s1"]
    # The grade-14 geometric theta22/24/26 payloads are the same typed
    # target sources as grade-18 geometric q2/q3/q4. Their extra s shifts
    # selector height by two; the archived first heights are 4/6/4.
    for q14,q18,degree in ((4,2,22),(5,3,24),(6,4,26)):
        p14=P06/f"actual-image-curvature-fourform-grade14-q{q14}-theta{degree}-{'00010' if q14%2==0 else '00100'}-longitudinal.bin"
        p18=P06/f"actual-image-curvature-fourform-grade18-q{q18}-theta{degree}-{'00010' if q18%2==0 else '00100'}-longitudinal.bin"
        assert sha(p14)==sha(p18)
    assert [(r["name"],r["lowest_h"]) for r in old_geo["rows"] if r["name"] in (
        "q2-theta22-00010","q3-theta24-00100","q4-theta26-00010")] == [
        ("q2-theta22-00010",4),("q3-theta24-00100",6),("q4-theta26-00010",4)]
    pbw = fock.load_pbw()
    inverse = {state:i for i,state in enumerate(pbw[0])}
    cache = {}
    rows=[]
    for inp,out in ROWS:
        if inp not in cache:
            cache[inp] = [image(terms,inp,pbw,inverse) for terms in prepared]
        values = [entry[0].get(out,0) for entry in cache[inp]]
        rows.append(values)
    assert rows == [
        [-1779148800,0,-17517772800,2919628800,-2471040],
        [0,-35481600,1231718400,91238400,0],
        [1067489280,18247680,-16149196800,2372198400,2471040],
        [2055905280,508231680,23843635200,-3487334400,9884160],
        [0,101376000,9306316800,-1115136000,0],
    ]
    pivots,_ = rref(rows,5)
    assert len(pivots) == 5
    det = determinant(rows)
    # All five source coordinates vary independently inside the C kernel,
    # including the q6 s-dressed direction. This does not quotient null jets.
    indices = [full["ordered_columns"].index(x["name"]) for x in sources]
    for branch in ("plus","minus"):
        K = full["branches"][branch]["C_integer_kernel_basis"]
        projected = [[v[i] for i in indices] for v in K]
        piv,_ = rref(projected,5)
        assert len(piv) == 5
    receipt = {"schema":"p06-grade14-h2-five-source-target-rank-v1","passed":True,
        "common_parameter":jets["parameter"],
        "operator_order":"right radical r on input, then T, then left Fhat; correction is Fhat C without right r",
        "source_columns":sources,
        "selected_rows":[{"input":pair[0],"output":pair[1],"values":row} for pair,row in zip(ROWS,rows)],
        "raw_target_rank":5,"raw_target_determinant":det,
        "projection_of_both_C_kernels_onto_five_source_coordinates_rank":5,
        "source_height_inventory":"After the h0 q5 30010 coefficient is zero, the first possible h2 terms are these four q4 hooks and the s-dressed q6 20010; all other channels begin h>=4 by boost grading and s dressing.",
        "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (JETS,OLD_JETS,OLD_GEO,FULL,H0,fock.PBW,fock.GAMMA,path)},
        "scope":"Exact rank-five h2 geometric right-Q target on five candidate source coordinates in both constrained C kernels. Ambient h1 correction images on four selected rows remain untested. This is not selector exclusion or full grade14 closure."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),det)


if __name__ == "__main__":
    main()
