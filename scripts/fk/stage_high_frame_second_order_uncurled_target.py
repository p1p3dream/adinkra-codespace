#!/usr/bin/env python3
"""Reinsert the exact independent t^2 uncurled metric and gravitino targets."""
import argparse
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path

from compile_high_frame_first_momentum_head import (
    enc,metric_rule,quotient_metric,quotient_spinor,spinor_rule,
)
from replay_explicit_high_frame_first_order import dec
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import digest,scaled_add
from stage_h26_coupled_symbol_probe import normalized_inputs,slots
from stage_high_frame_first_uncurled_correction import d0,inverse_insertions
from stage_high_frame_second_order_A3_target import form_quotient


def d1(coefficients):
    out={}
    for (o,w,*fields),z in coefficients.items():
        for j in slots(w&65535):
            add(out,(o+1,w^(1<<j),j,*fields),z*(-1)**((w>>(j+1)).bit_count()))
    return out


def hbar(fields):
    out={}
    for (o,w,a,b),z in fields.items():
        aa,bb=sorted((a or 1,b or 1))
        add(out,(o,w,aa,bb),
            z*(-1)**((a==0)+(b==0))*(2 if a!=b and aa==bb else 1))
    return out


def vbar(fields):
    out={}
    for (o,w,a,s),z in fields.items():
        add(out,(o,w,a or 1,s),-z if a==0 else z)
    return out


def known_order_one(data,targets,a29):
    out={}
    demand=dec(a29["required_H26_sharp_A29"])
    for phase in ("real","imag"):
        hm=hbar({k:v for k,v in dec(data["h_"+phase]).items() if k[0]==1})
        vt=vbar({k:v for k,v in dec(data["v_"+phase]).items() if k[0]==1})
        at=form_quotient({k:v for k,v in dec(data["A_"+phase]).items() if k[0]==1})
        for band in ("h27","h29"):
            scaled_add(hm,dec(targets[phase][band]),1)
        scaled_add(vt,dec(targets[phase]["v30"]),1)
        if phase=="real":
            scaled_add(at,{(1,*k):v for k,v in demand.items()},-Q(1,2))
        out[phase]=(hm,at,vt)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory
    b=d/"boost-projected"
    out=d/"second-order"
    cl,*_=normalized_inputs(a.root)
    rf=b/"intrinsic-head-and-Ward-residuals.json.gz"
    tf=b/"uncurled-correction-targets.json"
    af=out/"required-H26-A29.json"
    s=json.loads(af.read_bytes())
    assert s["intrinsic_first_order_sha256"]==digest(rf)
    assert s["first_gravity_targets_sha256"]==digest(tf)
    data=json.loads(gzip.decompress(rf.read_bytes()))
    targets=json.loads(tf.read_bytes())
    known=known_order_one(data,targets,s)
    computed={}
    sizes={}
    for phase,(h,A,v) in known.items():
        assert all(k[0]==1 for z in (h,A,v) for k in z)
        assert all(k[1].bit_count()==n for z,n in ((h,29),(A,29),(v,30)) for k in z)
        residual=quotient_spinor(d1(v))
        # Spin connection and flux are linear in p_m. Their t^2 readout on
        # fields of order one is the known t^1 operator with a shifted tag.
        h0={(0,*k[1:]):z for k,z in h.items()}
        A0={(0,*k[1:]):z for k,z in A.items()}
        R=quotient_spinor(spinor_rule(h0,A0,{},cl))
        scaled_add(residual,{(2,*k[1:]):z for k,z in R.items()},1)
        v2=inverse_insertions({k:-z for k,z in residual.items()},28,2)
        assert all(k[2]>=2 for k in v2)
        r=quotient_metric(d1(h))
        scaled_add(r,quotient_metric(metric_rule({},v2,cl)),1)
        h2=inverse_insertions({k:-z for k,z in r.items()},27,2)
        check=dict(residual)
        scaled_add(check,d0(v2),1)
        assert not check
        check=dict(r)
        scaled_add(check,d0(h2),1)
        assert not check
        computed[phase]=dict(v28=enc(v2),h27=enc(h2))
        sizes[phase]=dict(v28=len(v2),h27=len(h2),reverse_rows=len(residual),forward_rows=len(r))
    record=dict(schema="11d-high-frame-second-order-uncurled-independent-target-v1",
                source_head_intrinsic_sha256=digest(rf),first_gravity_targets_sha256=digest(tf),
                second_curled_A29_target_sha256=digest(af),sizes=sizes,
                targets=computed,orbit="p=t*(e0+e1)",
                exact_t_squared_uncurled_forward_and_reverse_reinsertion=True,
                scope=("Unique below the top exterior degree. The S2 literal realization still "
                       "needs the intrinsic t^2 response of S0 and t^1 response of the chosen S1."))
    (out/"required-uncurled-t2-potentials.json").write_text(json.dumps(record,sort_keys=True,separators=(",",":"))+"\n")
    print(sizes)


if __name__=="__main__":
    main()
