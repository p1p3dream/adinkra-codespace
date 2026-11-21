#!/usr/bin/env python3
"""Exact h4 target rank on the three remaining grade-14 first-height hooks."""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
from p06_grade14_first_hook_common_jets import transform
from p06_grade18_geometric_stream_rank import nullspace,rref
from p06_grade20_q3_h3_selector_span import exterior_transform

ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
JETS=P06/"actual-image-curvature-fourform-grade14-q3-h4-filtered-jets.json"
OLD=P06/"actual-image-curvature-fourform-grade18-hook-common-parameter-jets.json"
FULL=P06/"actual-image-curvature-fourform-grade14-full20-rank.json"
RED=P06/"actual-image-curvature-fourform-grade14-h0-h2-necessary-reduction.json"
EXE=ROOT/"results/p06_grade14_filtered_rotor_n4"
OUT=P06/"actual-image-curvature-fourform-grade14-h4-three-source-target-rank.json"
ROWS=((54817,26898),(6169,5739),(46241,27058))


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p,magic):
    b=p.read_bytes();assert b[:8]==magic
    n=struct.unpack_from("<I",b,8)[0];assert len(b)==12+12*n
    return dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))


def write(p,magic,items):
    p.write_bytes(magic+struct.pack("<I",len(items))+
                  b"".join(struct.pack("<Iq",m,v) for m,v in sorted(items.items())))


def row(prepared,inp,out,pbw,inverse):
    after={}
    for state,factor in right_q.right_charge_input(inp).items():
        for target,value in fock.source_action(state,prepared).items():
            after[target]=after.get(target,0)+factor*value
    after={k:v for k,v in after.items() if v}
    image,_=right_q.left_f_after_t(after,pbw,inverse)
    return image.get(out,0),len(after),len(image)


def determinant(a):
    return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])


def main():
    jets=json.loads(JETS.read_text());old=json.loads(OLD.read_text())
    full=json.loads(FULL.read_text());reduction=json.loads(RED.read_text())
    assert jets["passed"] and old["passed"] and full["passed"] and reduction["passed"]
    gb=fock.GAMMA.read_bytes();assert gb[:8]==b"SQPGATE1"
    g=np.frombuffer(gb,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+g[0]@(g[1]+g[6])
    opts={i:[(j,int(forward[j,i])) for j in range(32) if forward[j,i]] for i in range(32)}
    opts_path=P06/"actual-image-curvature-fourform-grade14-q3-h4-forward-rotor-options.bin"
    choices=[]
    for i in range(32):
        a=opts[i];assert len(a)==2
        choices.extend((*next(x for x in a if x[0]<16),*next(x for x in a if x[0]>=16)))
    assert opts_path.read_bytes()==struct.pack("<128i",*choices)
    prepared=[];entries=[]
    for item in jets["entries"]:
        copy=item["copy"]
        source=ROOT/item["payload"]
        assert sha(source)==item["payload_sha256"]
        split=load(source,b"P06H14J1")
        numerator_path=P06/f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-common-h4-forward-numerator.bin"
        numerator=load(numerator_path,b"P06F14O1")
        assert all(v%64==0 for v in numerator.values())
        sample=dict(list(sorted(split.items()))[:8])
        sample_input=P06/f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-forward-sample.bin"
        sample_output=P06/f"actual-image-curvature-fourform-grade14-q3-20100-copy{copy}-forward-sample-out.bin"
        write(sample_input,b"P06F14I1",sample)
        subprocess.run([str(EXE),str(sample_input),str(opts_path),str(sample_output),"-1"],check=True,capture_output=True)
        assert load(sample_output,b"P06F14O1")==transform(sample,opts)
        unit={m:v//64 for m,v in numerator.items()}
        prepared.append(fock.terms(sorted(unit.items())))
        entries.append({"name":f"q3-theta20-20100-copy{copy}","split_terms":len(split),
                        "unit_terms":len(unit),"forward_rotor_integer_scale":64,
                        "split_payload_sha256":sha(source),"forward_numerator_sha256":sha(numerator_path),
                        "eight_mask_forward_canary_sha256":sha(sample_output)})
    hook=next(x for x in old["entries"] if x["label"]=="q3-20100")
    block=next(x for x in hook["blocks"] if x["height"]==2)
    source=ROOT/block["split_payload"]
    assert sha(source)==block["split_payload_sha256"]
    split=load(source,b"P06H18J1")
    unit=exterior_transform(split,forward,16)
    prepared.append(fock.terms(sorted(unit.items())))
    entries.append({"name":"q5-theta24-20100-s1","split_terms":len(split),
                    "unit_terms":len(unit),"forward_rotor_integer_scale":16,
                    "height_shift":"grade18 q3 h2 multiplied by s becomes grade14 q5 h4",
                    "split_payload_sha256":sha(source)})
    assert [x["name"] for x in entries]==["q3-theta20-20100-copy1","q3-theta20-20100-copy3","q5-theta24-20100-s1"]
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    selected=[];matrix=[]
    for inp,out in ROWS:
        values=[row(prep,inp,out,pbw,inverse) for prep in prepared]
        matrix.append([v[0] for v in values])
        selected.append({"input":inp,"output":out,"values":[v[0] for v in values],
                         "after_T_supports":[v[1] for v in values],"Fhat_supports":[v[2] for v in values]})
    assert matrix==[[395366400,1094860800,131788800],[0,-45619200,0],[-197683200,1733529600,-131788800]]
    det=determinant(matrix);assert det==1188491092580892672000000
    indices=[full["ordered_columns"].index(e["name"]) for e in entries]
    for branch in ("plus","minus"):
        K=reduction["branches"][branch]["remaining_source_basis"]
        assert len(K)==11 and len(rref([[v[i] for i in indices] for v in K],3)[0])==3
    receipt={"schema":"p06-grade14-h4-three-source-target-rank-v1","passed":True,
             "common_parameter":"A'=w1 wedge (v2 wedge v3 wedge v4), i_p A'=B/2",
             "operator_order":"right radical r on input, then source T, then left Fhat; correction is Fhat C without right r",
             "source_columns":entries,"selected_rows":selected,"raw_target_rank":3,"raw_target_determinant":det,
             "projection_of_both_11D_remaining_source_kernels_onto_three_coordinates_rank":3,
             "correction_warning":"At h4, the complete regular correction height h3 is N3,j0 plus s*N1,j1. N1 zero rows are known, but N3 must be checked on these three rows before any selector elimination.",
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (JETS,OLD,FULL,RED,fock.GAMMA,fock.PBW,opts_path,EXE)},
             "scope":"Exact rank-three geometric h4 target on the remaining q3 two-copy plus s-dressed q5 source coordinates. No h3 correction or grade14 exclusion inference."}
    OUT.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(sha(OUT),det)


if __name__=="__main__":main()
