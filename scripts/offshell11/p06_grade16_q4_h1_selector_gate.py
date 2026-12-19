#!/usr/bin/env python3
"""Exact two-copy grade-16 q4 h1 selector and complete ambient N0 row gate."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import p06_grade24_h3_f1_probe as fock
import p06_grade24_h3_right_q_type768_probe as right_q
import p06_selector_n0_two_highest_row_independent_audit as n0
import p06_selector_n1_128_live_total768_unit_rows as inverse_api
import p06_selector_split_to_unit_fock_adapter as rotor_api
import p06_selector_split_to_unit_physical_adapter_audit as physical
import vector_grade14_transverse_scalar_coordinate_charge_dual as join_api
from p06_grade20_q3_h3_selector_span import exterior_transform


ROOT=Path(__file__).resolve().parents[2]
P06=ROOT/"docs/11d-offshell-work/P06"
JETS=P06/"actual-image-curvature-fourform-grade16-aux-hook-common-jets.json"
N0=P06/"actual-image-selector-n0-total768-highest-physical-sources.json"
FULL13=P06/"actual-image-curvature-fourform-grade16-full13-stream-rank.json"
GEO=P06/"actual-image-curvature-fourform-grade16-geometric-common-parameter-jets.json"
EXTRA=P06/"actual-image-curvature-fourform-grade16-q1-q3-common-parameter-jets.json"
PBW=fock.PBW


def sha(p:Path)->str:return hashlib.sha256(p.read_bytes()).hexdigest()


def load_split(path:Path)->dict[int,int]:
    b=path.read_bytes();assert b[:8]==b"P06H16J1"
    n=struct.unpack_from("<I",b,8)[0];assert len(b)==12+12*n
    out=dict(struct.unpack_from("<Iq",b,12+12*i) for i in range(n))
    assert len(out)==n
    return out


def target_row(prepared:list,unit:dict[int,int],inp:int,out:int,pbw,inverse)->tuple[int,int,int]:
    assert right_q.right_charge_input(inp)
    after=defaultdict(int)
    for state,factor in right_q.right_charge_input(inp).items():
        for target,value in fock.source_action(state,prepared).items():
            after[target]+=factor*value
    after={k:v for k,v in after.items() if v}
    if not after:return 0,0,0
    image,checks=right_q.left_f_after_t(after,pbw,inverse)
    return image.get(out,0),len(after),len(image)


def correction_row(records:list,inp:int,out:int,h,join,pbw,inverse)->tuple[list[int],int,int]:
    split_input=inverse_api.inverse_phys(inp,h)
    ket=n0.contract(records,split_input,join)
    unit=defaultdict(lambda:[0,0])
    for (active,radial),value in ket.items():
        for state,coefficient in physical.physical_basis(active,radial,h).items():
            unit[state][0]+=coefficient*value[0]
            unit[state][1]+=coefficient*value[1]
    unit={state:tuple(value) for state,value in unit.items() if value[0] or value[1]}
    states,starts,sizes,offsets,matrix=pbw
    result=[0,0]
    for state,value in unit.items():
        index=inverse[state]
        for j in range(sizes[index]):
            target_index=starts[index]+j
            if states[target_index]!=out:continue
            if abs(fock.charge(out))!=6:continue
            raw=matrix[offsets[index]+j]
            assert raw%256==0
            factor=raw//256+(660 if target_index==index else 0)
            result[0]+=factor*value[0]
            result[1]+=factor*value[1]
    return result,len(ket),len(unit)


def main()->None:
    jets=json.loads(JETS.read_text());n0_source=json.loads(N0.read_text())
    assert jets["passed"] and n0_source["passed"]
    full13=json.loads(FULL13.read_text());geo=json.loads(GEO.read_text());extra=json.loads(EXTRA.read_text())
    assert full13["passed"] and full13["complete_grade16_strict_regular_source_family"]
    assert geo["passed"] and extra["passed"]
    assert all(row["lowest_h"]>=3 for row in geo["rows"])
    assert all(all(block["height"]>=3 for block in row["blocks"]) for row in extra["rows"])
    for branch in ("plus","minus"):
        kernel=full13["branch_results"][branch]["integer_kernel_basis"]
        assert len(kernel)==10 and len(kernel[0])==13
        assert sorted(set(tuple(v[10:12]) for v in kernel if v[10] or v[11]))==[(0,114),(19,0)]
    q4=[e for e in jets["entries"] if e["label"]=="20010"]
    assert len(q4)==2 and [e["copy"] for e in q4]==[1,2]
    b=fock.GAMMA.read_bytes();assert b[:8]==b"SQPGATE1"
    gamma=np.frombuffer(b,dtype="<i2",count=11*32*32,offset=72).astype(np.int64).reshape(11,32,32)
    forward=np.eye(32,dtype=np.int64)+gamma[0]@(gamma[1]+gamma[6])
    pbw=fock.load_pbw();inverse={state:i for i,state in enumerate(pbw[0])}
    h=rotor_api.load_h();_,join=join_api.read_join()
    unit_sources=[]
    for entry in q4:
        block=next(x for x in entry["blocks"] if x["height"]==1)
        assert block["N"]==1 and block["s_order"]==0
        p=ROOT/block["split_payload"]
        assert sha(p)==block["split_payload_sha256"]
        unit=exterior_transform(load_split(p),forward,entry["rotor_scale"])
        unit_sources.append((unit,fock.terms(sorted(unit.items()))))
    selected=((54817,26898),(6169,5739))
    target=[];corrections=[];supports=[]
    for inp,out in selected:
        row=[];raw_support=[]
        for unit,prepared in unit_sources:
            value,after_n,image_n=target_row(prepared,unit,inp,out,pbw,inverse)
            row.append(value);raw_support.append({"after_T":after_n,"Fhat_output":image_n})
        target.append(row);supports.append(raw_support)
        correction=[]
        for item in n0_source["entries"]:
            value,split_n,unit_n=correction_row(item["typed_free_records"],inp,out,h,join,pbw,inverse)
            correction.append({"sector":item["sector"],"selected_row":value,
                               "split_ket_support":split_n,"unit_ket_support":unit_n})
            assert value==[0,0]
        corrections.append(correction)
    assert target==[[98841600,0],[0,-1267200]]
    determinant=target[0][0]*target[1][1]-target[0][1]*target[1][0]
    assert determinant==-125252075520000
    mutations=[]
    for copy_index,mask,coefficient,inp,out,delta in (
        (0,2148397056,936,54817,26898,-2640),
        (1,1180731408,-60,6169,5739,-5280),
    ):
        original=unit_sources[copy_index][0]
        assert original[mask]==coefficient
        changed=dict(original);changed[mask]+=1
        new_value,_,_=target_row(fock.terms(sorted(changed.items())),changed,inp,out,pbw,inverse)
        assert new_value-target[copy_index][copy_index]==delta
        mutations.append({"copy":copy_index+1,"unit_mask":mask,"old_coefficient":coefficient,
                          "selected_row_delta":delta})
    receipt={"schema":"p06-grade16-q4-h1-selector-gate-v1","passed":True,
             "common_parameter":jets["common_parameter"],
             "source_normalization":"actual T(A'), with i_p A'=B/2, not geometric 2T(A')",
             "operator_order":"right radical r on input, then source T, then left Fhat; correction is Fhat C without right r",
             "rows":[{"unit_input_output":list(pair),"q4_copy1_copy2_target":target[i],
                      "target_supports":supports[i],"complete_N0_two_highest_correction":corrections[i]}
                     for i,pair in enumerate(selected)],
             "q4_two_copy_target_minor":determinant,
             "one_source_coefficient_mutations":mutations,
             "N0_total_type768_highest_multiplicity":2,
             "full13_constrained_source_kernel_dimension_both_branches":10,
             "q4_coefficient_projection_rank_in_both_C_kernels":2,
             "input_sha256":{str(p.relative_to(ROOT)):sha(p) for p in (JETS,N0,FULL13,GEO,EXTRA,PBW,join_api.JOIN)},
             "scope":"The two q4 20010 grade16 hook columns have independent h1 selector target rows on common physical84 A', while both complete ambient N0 type768 highest corrections vanish on those rows. Since no other grade16 source column starts at h1, this forces both q4 coefficients zero in the strict regular first-selector category. No higher-height, other-grade, mixed-grade or off-shell inference."}
    out=P06/"actual-image-curvature-fourform-grade16-q4-h1-selector-gate.json"
    out.write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(out,sha(out),target,determinant)


if __name__=="__main__":main()
