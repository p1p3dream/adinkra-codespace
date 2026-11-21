#!/usr/bin/env python3
"""Independent selected-row replay of the grade14 h4 three-hook target."""
import hashlib
import json
import struct
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import p06_grade24_h3_f1_probe as pbwlib
from p06_grade20_q3_h3_selector_span import exterior_transform

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / "docs/11d-offshell-work/P06"
PRIMARY = P06 / "actual-image-curvature-fourform-grade14-h4-three-source-target-rank.json"
JETS = P06 / "actual-image-curvature-fourform-grade14-q3-h4-filtered-jets.json"
OLD = P06 / "actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json"
FULL = P06 / "actual-image-curvature-fourform-grade14-full20-rank.json"
RED = P06 / "actual-image-curvature-fourform-grade14-h0-h2-necessary-reduction.json"
GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
OUT = P06 / "actual-image-curvature-fourform-grade14-h4-three-source-independent-audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, magic):
    raw = path.read_bytes()
    assert raw[:8] == magic
    n = struct.unpack_from("<I", raw, 8)[0]
    assert len(raw) == 12 + 12*n
    return dict(struct.unpack_from("<Iq", raw, 12+12*i) for i in range(n))


def metric(i):
    return 1 if ((i & 21).bit_count() + i.bit_count()) & 1 else -1


def gen_action(g, state):
    bit = g if g < 16 else 31-g
    occupied = state >> bit & 1
    if occupied != (g < 16):
        return 0, state
    coeff = -1 if (state & ((1 << bit)-1)).bit_count() & 1 else 1
    if g < 16:
        coeff *= 2*metric(bit)
    return coeff, state ^ (1 << bit)


def word_action(mask, state):
    sequence = [g for bit in range(16) for g in (bit, 31-bit) if mask >> g & 1]
    inversions = sum(a > b for i, a in enumerate(sequence) for b in sequence[i+1:])
    coeff = -1 if inversions & 1 else 1
    target = state
    for bit in range(15, -1, -1):
        ann, cre = (mask >> bit & 1), (mask >> (31-bit) & 1)
        if ann and cre:
            coeff *= metric(bit) * (-1 if target >> bit & 1 else 1)
        elif ann or cre:
            factor, target = gen_action(bit if ann else 31-bit, target)
            if not factor:
                return 0, target
            coeff *= factor
    return coeff, target


def right_charge(state):
    out = defaultdict(int)
    for g, sign in ((0, 1), (16, -1)):
        coeff, target = gen_action(g, state)
        out[target] += sign*coeff
    return {k:v for k,v in out.items() if v}


def rank(rows):
    a = [[Fraction(v) for v in row] for row in rows]
    nr,nc=len(a),len(a[0]); k=0
    for c in range(nc):
        r=next((r for r in range(k,nr) if a[r][c]),None)
        if r is None:continue
        a[k],a[r]=a[r],a[k]
        pivot=a[k][c]
        a[k]=[x/pivot for x in a[k]]
        for r in range(k+1,nr):
            factor=a[r][c]
            if factor:a[r]=[x-factor*y for x,y in zip(a[r],a[k])]
        k+=1
        if k==nr:break
    return k


def det3(a):
    return (a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
            -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
            +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]))


def main():
    primary=json.loads(PRIMARY.read_text());jets=json.loads(JETS.read_text())
    old=json.loads(OLD.read_text());full=json.loads(FULL.read_text());red=json.loads(RED.read_text())
    assert all(x["passed"] for x in (primary,jets,old,full,red))
    for name,digest in primary["input_sha256"].items():assert sha(ROOT/name)==digest
    sources=[]
    for entry in jets["entries"]:
        copy=entry["copy"]
        path=P06/f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-common-h4-forward-numerator.bin"
        unit_numer=load(path,b"P06F14O1")
        assert sha(path)==primary["source_columns"][len(sources)]["forward_numerator_sha256"]
        assert all(v%64==0 for v in unit_numer.values())
        sources.append({m:v//64 for m,v in unit_numer.items()})
    hook=next(x for x in old["entries"] if x["label"]=="q3-20100")
    block=next(x for x in hook["blocks"] if x["height"]==2)
    split=load(ROOT/block["split_payload"],b"P06H18J1")
    # Saved gamma bridge rather than the filtered rotor producer's options.
    gb=GAMMA.read_bytes();assert gb[:8]==b"SQPGATE1"
    import numpy as np
    g=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+g[0]@(g[1]+g[6])
    sources.append(exterior_transform(split,forward,16))
    assert [len(x) for x in sources]==[269356,597328,26768]
    pbw=pbwlib.load_pbw();states,starts,sizes,offsets,matrix=pbw
    target_outputs=[x["output"] for x in primary["selected_rows"]]
    f_rows={out:{} for out in target_outputs}
    for index,state in enumerate(states):
        for j in range(sizes[index]):
            pos=starts[index]+j
            output=states[pos]
            if output not in f_rows:continue
            value=matrix[offsets[index]+j]
            assert value%256==0
            coeff=value//256+(660 if index==pos else 0)
            if coeff:f_rows[output][state]=coeff
    assert [len(f_rows[o]) for o in target_outputs]==[2,2,2]
    matrix3=[]
    for record in primary["selected_rows"]:
        inp,out=record["input"],record["output"]
        inputs=right_charge(inp)
        values=[]
        for source in sources:
            total=0
            wanted=f_rows[out]
            for mask,coeff in source.items():
                for state,rcoef in inputs.items():
                    factor,target=word_action(mask,state)
                    if factor and target in wanted:
                        total+=coeff*rcoef*factor*wanted[target]
            values.append(total)
        assert values==record["values"]
        matrix3.append(values)
    determinant=det3(matrix3)
    assert determinant==primary["raw_target_determinant"]==1188491092580892672000000
    names=full["ordered_columns"]
    idx=[names.index(x["name"]) for x in primary["source_columns"]]
    for branch in ("plus","minus"):
        K=red["branches"][branch]["remaining_source_basis"]
        assert rank([[v[i] for i in idx] for v in K])==3
    result={"schema":"p06-grade14-h4-three-source-independent-audit-v1",
            "passed":True,"primary_sha256":sha(PRIMARY),
            "source_jets_sha256":sha(JETS),"source_unit_supports":[len(x) for x in sources],
            "selected_Fhat_row_supports":{str(k):v for k,v in f_rows.items()},
            "target_matrix":matrix3,"determinant":determinant,
            "scope":"Independent literal Clifford word, right radical charge, and archived PBW selected-row replay of the raw three-hook h4 target. Correction h3=N3+sN1 remains untested here."}
    OUT.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(sha(OUT))


if __name__=="__main__":main()
