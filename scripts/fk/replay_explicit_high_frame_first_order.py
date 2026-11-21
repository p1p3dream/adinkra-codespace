#!/usr/bin/env python3
"""Evaluate and replay the full literal rational S1 for the rank-one null jet."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
import gzip
import json
from math import lcm
from pathlib import Path
import struct

import numpy as np

from compile_high_frame_first_momentum_head import (
    d_apply,enc,metric_rule,quotient_metric,quotient_spinor,
)
from materialize_high_frame_coupled_spinor import solve
from materialize_high_frame_metric_tiles import apply_metric
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL,digest,scaled_add
from stage_h26_coupled_symbol_probe import bitmask,normalized_inputs,offsets,slots


def dec(a):
    return {tuple(k):Q(n,d) for *k,n,d in a}


def load(directory):
    b=directory/"boost-projected"
    target=b/"uncurled-correction-targets.json"
    met=directory/"explicit-uncoupled-metric-H26-H28.json"
    real=directory/"explicit-real-v30-H26.json"
    ex=json.loads((directory/"literal-first-order-existence-sealed.json").read_bytes())
    tiles,r=(json.loads(p.read_bytes()) for p in (met,real))
    assert tiles["target_sha256"]==r["target_sha256"]==ex["exact_correction_rhs_sha256"]==digest(target)
    return b,target,met,real,tiles,r


def stage(root,directory,out):
    _,_,met,_,tiles,_=load(directory)
    _,raw,_,_,_,_,_=normalized_inputs(root)
    req=defaultdict(set)
    for w,i in (*dec(tiles["H26_imag"]),*dec(tiles["H28_real"])):
        for labels in combinations(slots(ALL^w),4):
            req[bitmask(labels)].update(32*a+s for a,s,_ in raw[i])
    q=sorted(req)
    requested=[[m,slot] for m in q for slot in sorted(req[m])]
    idx={tuple(k):i for i,k in enumerate(requested)}
    sample=directory/"H26-real-block-sample"
    baseline=(sample/"quartic-requests.bin").read_bytes()
    old=json.loads((sample/"requests.json").read_bytes())
    assert digest(sample/"quartic-requests.bin")==old["quartic_requests_sha256"]
    n0,_,*other=struct.unpack_from("<5I",baseline,8)
    new=(baseline[:8]+struct.pack("<5I",len(q),len(requested),*other)
         +np.asarray(q,dtype="<u4").tobytes()
         +np.asarray([[idx.get((m,i),-1) for i in range(352)] for m in q],dtype="<i4").tobytes()
         +baseline[28+353*4*n0:])
    out.mkdir(parents=True,exist_ok=True)
    f=out/"quartic-requests.bin"
    f.write_bytes(new)
    (out/"request.json").write_text(json.dumps(dict(
        rows=requested,tile_source_sha256=digest(met),request_sha256=digest(f),
        baseline_request_sha256=old["quartic_requests_sha256"]),separators=(",",":"))+"\n")
    print(f"Staged {len(requested)} raw slots on {len(q)} quartets.")


def load_bank(meta,path,key):
    r=json.loads(meta.read_bytes())
    i=r[key]
    x=np.fromfile(path,dtype="<i8").reshape(len(i),11)
    return {tuple(k):a for k,a in zip(i,x)}


def sharp_spinor(words,raw,sh,cs,bank):
    out={}
    den=lcm(*(x.denominator for x in words.values()))
    for (word,i),x in words.items():
        u=x.numerator*(den//x.denominator)
        complement=ALL^word
        for p in combinations(slots(complement),4):
            m=bitmask(p)
            holes=complement^m
            sign=(-1)**sum(j>k for k in p for j in slots(holes))
            off=offsets(p)^cs
            for a,s,w in raw[i]:
                for b,y in enumerate(bank[m,32*a+s]):
                    if y:
                        add(out,(ALL^holes,b,off^s^sh[a]^sh[b]),sign*u*w*int(y))
    return {k:Q(x,den) for k,x in out.items()}


def qv(rows):
    out={}
    for (w,a,s),x in rows.items():
        add(out,(w,a or 1,s),(-x if a==0 else x))
    return out


def finish(root,directory,out,solver,threads):
    b,target,met,real,tiles,r=load(directory)
    expect=json.loads(target.read_bytes())
    cl,raw,metric,labels,sh,cs,_=normalized_inputs(root)
    sample=directory/"H26-real-block-sample"
    f=out/"quartic-output.i64"
    rq=json.loads((out/"request.json").read_bytes())
    assert rq["request_sha256"]==digest(out/"quartic-requests.bin")
    assert rq["tile_source_sha256"]==digest(met)
    assert (out/"gpu-output.sha256").read_text().split()[0]==digest(f)
    ref=out/"independent-all-quartics.json"
    rr=json.loads(ref.read_bytes())
    assert rr["different_cells"]==0 and rr["cells"]==11*len(rq["rows"])
    extra=load_bank(out/"request.json",f,"rows")
    bf=sample/"quartic-output.i64"
    assert digest(bf)==(sample/"gpu-output.sha256").read_text().split()[0]
    bank=load_bank(sample/"requests.json",bf,"requests")
    for k,v in extra.items():
        assert k not in bank or np.array_equal(bank[k],v)
        bank[k]=v
    metric26=dec(tiles["H26_imag"])
    metric28=dec(tiles["H28_real"])
    spin26=dec(r["H26_imag"])
    # Both metric26 and spin26 are imaginary. Their v response is real,
    # so cancel the metric packet's projected quartic residual in that phase.
    bad=qv(sharp_spinor(metric26,raw,sh,cs,bank))
    ((nullfix,coeff),),ids,matrix=solve(directory,[bad],solver,threads)
    total26=dict(metric26)
    scaled_add(total26,spin26,1)
    scaled_add(total26,nullfix,-1)
    # Recompute both uncurl equations from the combined raw source readouts.
    hm_i=apply_metric(total26,metric,labels)
    hm_r=apply_metric(metric28,metric,labels)
    vr=qv({k:v/(4*23760) for k,v in sharp_spinor(total26,raw,sh,cs,bank).items()})
    vi=qv({k:-v/(4*23760) for k,v in sharp_spinor(metric28,raw,sh,cs,bank).items()})
    assert hm_i=={k[1:]:v for k,v in dec(expect["imag"]["h27"]).items()}
    assert hm_r=={k[1:]:v for k,v in dec(expect["real"]["h29"]).items()}
    assert vr=={k[1:]:v for k,v in dec(expect["real"]["v30"]).items()}
    assert not vi  # The possible top-degree v32 is on the literal n-gradient.
    res=b/"intrinsic-head-and-Ward-residuals.json.gz"
    assert digest(res)==json.loads((b/"sealed.json").read_bytes())["residual_archive_sha256"]
    first=json.loads(gzip.decompress(res.read_bytes()))
    def stage_first(rows):
        return {(1,*k):v for k,v in rows.items()}
    counts={}
    for phase,h,v in (("real",hm_r,vr),("imag",hm_i,vi)):
        fbar=dec(first["metric_residual_"+phase])
        vbar=dec(first["reverse_residual_"+phase])
        counts[phase]={"metric_residual_cells":len(fbar),"reverse_residual_cells":len(vbar)}
        scaled_add(fbar,quotient_metric(metric_rule(stage_first(h),stage_first(v),cl)),1)
        scaled_add(vbar,quotient_spinor(d_apply(stage_first(v),None,cl["gamma_columns"])),1)
        assert not fbar and not vbar
    r=dict(schema="11d-literal-high-frame-rational-S1-v1",
           exact_source_head_sha256=digest(b/"source-head.json"),
           h26_matrix_sha256=digest(matrix),h26_real_v30_seed_sha256=digest(real),
           tile_source_sha256=digest(met),target_sha256=digest(target),
           new_quartic_reference_sha256=digest(ref),new_quartic_i64_sha256=digest(f),
           old_quartic_i64_sha256=digest(bf),source_XOR_sector=16,source_boost=3,
           coefficient_convention="t*(real+i*imag)*H_basis/sqrt(i); same literal extraction as S0",
           H26_imag=enc(total26),H28_real=enc(metric28),scale_zero=True,
           metric_seed_unwanted_real_spinor_cells=len(bad),
           corrective_packet_coefficients_before_subtraction=enc({(i,):v for i,v in zip(ids,coeff)}),
           exact_uncurled_forward_and_reverse_replay=True,
           initial_residual_cells=counts,uncurled_residual_cells_after_correction=0,
           curvature_unchanged_from_S0_over_t_squared_zero=True,
           scope="One explicit rank-one null t^2=0 source lift, not an order-two, off-shell, or fixed-77 claim.")
    save=directory/"explicit-first-order-rational-S1.json"
    save.write_text(json.dumps(r,sort_keys=True,indent=2)+"\n")
    print(f"Exact both-law replay: {len(total26)} H26 and {len(metric28)} H28 terms, "
          f"{len(bad)} removed spinor cells, zero remaining residuals.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--solver",type=Path)
    p.add_argument("--threads",type=int,default=4)
    a=p.parse_args()
    if a.solver is None:
        stage(a.root,a.directory,a.out)
    else:
        finish(a.root,a.directory,a.out,a.solver,a.threads)


if __name__=="__main__":
    main()
