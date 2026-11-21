#!/usr/bin/env python3
"""Certify characteristic-zero simultaneous first-order solvability."""
import argparse
from fractions import Fraction
import json
from pathlib import Path
import struct

import numpy as np
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import normalized_inputs,slots,offsets
from reconstruct_high_frame_source_head import gxor
from verify_frozen_pure_scale_origin_operator import direct_scale_leading


def determinant(a,p):
    a=(a.astype(np.int64)%p).copy()
    n,m=a.shape
    assert n==m
    det=1
    for i in range(n):
        nz=np.flatnonzero(a[i:,i])
        assert len(nz),(i,"singular pivot minor")
        j=i+int(nz[0])
        if j!=i:
            a[[i,j],i:]=a[[j,i],i:]
            det=-det
        v=int(a[i,i])
        det=det*v%p
        ff=a[i+1:,i]*pow(v,-1,p)%p
        a[i+1:,i:]=(a[i+1:,i:]-ff[:,None]*a[i,i:])%p
    return det%p


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("directory",type=Path)
    a=p.parse_args()
    o=a.directory
    b=o/"boost-projected"
    sample=o/"H26-real-block-sample"
    rank=json.loads((sample/"matrix.json").read_bytes())
    req=json.loads((sample/"requests.json").read_bytes())
    assert rank["stage_sha256"]==digest(sample/"requests.json")
    assert rank["raw_quartic_sha256"]==digest(sample/"quartic-output.i64")
    reference=sample/"independent-all-quartics.json"
    exact_reference=json.loads(reference.read_bytes())
    assert exact_reference["cells"]==req["request_count"]*11
    assert exact_reference["different_cells"]==0
    source=b/"source-head.json"
    assert json.loads(source.read_bytes())["boost_projector"]["unchanged_full_A3_and_metric_leading_checks"]
    assert json.loads((b/"sealed.json").read_bytes())["head_sha256"]==digest(source)
    stage=json.loads((b/"correction-stage.json").read_bytes())
    targ=b/"uncurled-correction-targets.json"
    assert stage["matrix_targets_sha256"]==digest(targ)==req["targets_sha256"]
    raw=json.loads(targ.read_bytes())
    assert not raw["real"]["h27"] and not raw["imag"]["v30"]
    cl,raw_h,metric,labels,sh,cs,wire=normalized_inputs(a.root)
    tau=req["sector"]
    assert tau==16 and req["boost"]==3 and rank["rows"]==1080
    # Check all original literal stencil shifts, not only the sampled quartets.
    c=0
    for m,kind,k,l,v,axis,z in struct.iter_unpack("<7i",wire[12:]):
        if kind==0:
            assert gxor(m,sh) == gxor(k,sh)^gxor(l,sh)^sh[v]
            c+=1
    assert c==44550
    scale=direct_scale_leading(cl,wire)
    for m,terms in scale.items():
        assert all(offsets(slots(mask))==gxor(m,sh)^cs for mask in terms)
    for phase,fields in raw.items():
        for field,rows in fields.items():
            for o1,word,i,j,num,den in rows:
                assert o1==1 and num and den
                holes=slots(ALL^word)
                bw=sum(1 if k<16 else -1 for k in holes)
                bw-=2*(i==1)
                bw+=(1 if j>=16 else -1) if field=="v30" else -2*(j==1)
                assert bw==3
                if field in ("h27","v30"):
                    x=offsets(holes)^sh[i]^ (j if field=="v30" else sh[j])
                    assert x==tau
    # Independently recheck every packet's metric cancellation and raw boost.
    for comp,coefs in req["packets"]:
        mask=ALL^sum(1<<d for d in comp)
        h={}
        rawcols={}
        for i,z in coefs:
            for v,s,c0 in raw_h[i]:
                add(rawcols,(v,s),c0*z)
                assert offsets(comp)^s^cs^sh[v]==tau
            for (d,j),w in metric[i].items():
                if d not in comp:
                    continue
                a0,b0=labels[j]
                e,f=sorted((a0 or 1,b0 or 1))
                sign=(-1)**((mask>>(d+1)).bit_count()+(a0==0)+(b0==0))
                add(h,(mask|(1<<d),e,f),z*w*sign*(2 if e==f and a0!=b0 else 1))
        assert not h
        wt=sum(1 if z<16 else -1 for z in comp)
        for (v,s),z in rawcols.items():
            diagonal=wt+(1 if s<16 else -1)
            assert diagonal*z-(2*rawcols.get((1-v,s),0) if v<2 else 0)==3*z
    mat=sample/"metric-null-v30.i64"
    assert digest(mat)==rank["exact_coefficient_matrix_sha256"]
    lines=(sample/"rank-257-pivots.txt").read_text().splitlines()
    dr=json.loads(lines[0]);ids=json.loads(lines[1])
    assert len(ids)==len(set(ids))==dr["rank"]==1080
    x=np.fromfile(mat,dtype="<i8").reshape(rank["columns"],rank["rows"])
    pivot=x[ids,:]
    d=determinant(pivot,257)
    gpu={}
    for p0 in (257,509):
        for op in ("","aug-"):
            f=sample/f"rank-{op}{p0}.json"
            rec=json.loads(f.read_bytes())
            assert rec["rank"]==1080 and rec["rows"]==1080 and rec["prime"]==p0
            gpu[f.name]={"sha256":digest(f),"rank":rec["rank"],"columns":rec["columns"]}
    proof=dict(schema="11d-literal-high-frame-first-order-source-existence-v1",
               source_head_sha256=digest(source),exact_correction_rhs_sha256=digest(targ),
               exact_matrix_sha256=digest(mat),rank_results=gpu,
               exact_independent_quartic_checks=exact_reference["cells"],
               independent_quartic_replay_sha256=digest(reference),
               nonzero_1080_minor={"prime":257,"determinant":d,"packet_indices":ids},
               independently_checked_zero_metric_packets=len(req["packets"]),
               all_literal_frame_cubic_xor_identities=c,scale_A3_xor_identities=True,
               boost_3_sector_16_v30_target_dimension=1080,
               simultaneous_h27_v30_source_image_surjective_on_required_sector=True,
               full_first_order_literal_uncurled_source_existence=True,
               explicit_expanded_rational_S1_representative=False,
               scope=("Characteristic-zero existence of a parity-preserving literal source over p=t n, t^2=0, "
                      "with nonzero first-order null matter curvature. Not higher momentum, off-shell F, or K."))
    (o/"literal-first-order-existence-sealed.json").write_text(json.dumps(proof,sort_keys=True,indent=2)+"\n")
    print("First-order literal source correction exists. 1080-minor determinant modulo 257:",d)


if __name__=="__main__":
    main()
