#!/usr/bin/env python3
"""Lift the independent real h27 correction at order two and boost five."""
import argparse
import gzip
import json
from math import lcm
from pathlib import Path

from compile_high_frame_first_momentum_head import enc
from materialize_high_frame_metric_tiles import lift
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import normalized_inputs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    p.add_argument("--h24",action="store_true")
    a=p.parse_args()
    d=a.directory/"second-order"
    target=d/"required-S2-metric-targets.json.gz"
    t=json.loads(gzip.decompress(target.read_bytes()))
    _,raw,met,labels,sh,cs,_=normalized_inputs(a.root)
    if a.h24:
        den=int(t["target_H24_imag_h25_common_denominator_hex"],16)
        req=[(w,i,j,int(n,16),1) for w,i,j,n in t["target_H24_imag_h25"]]
        z,hist=lift(req,25,met,labels,raw,sh,cs,boost=5,target_radical=1)
        assert all(w.bit_count()==24 and ((ALL^w)>>16).bit_count()==2 for w,_ in z)
        dz=lcm(*(v.denominator for v in z.values()))
        v=dict(schema="11d-frame-H24-imag-order-two-metric-seed-v1",
               target_sha256=digest(target),exact_h25_metric_replay=True,
               rank_distribution=hist,includes_any_v28_compensation=False,
               H24_imag_common_denominator_hex=format(den*dz,"x"),
               H24_imag=[[w,j,format(int(x*dz),"x")] for (w,j),x in sorted(z.items())],
               scope="Exact imaginary metric seed only. Any induced real v28 still needs matching.")
        (d/"explicit-S2-imag-H24-metric-seed.json.gz").write_bytes(
            gzip.compress(json.dumps(v,sort_keys=True,separators=(",",":")).encode(),mtime=0))
        print("Order-two imaginary metric seed:",len(z),"terms in",sum(hist.values()),"tiles.")
        return
    den=int(t["target_H26_real_h27_common_denominator_hex"],16)
    req=[(w,i,j,int(n,16),den) for w,i,j,n in t["target_H26_real_h27"]]
    z,hist=lift(req,27,met,labels,raw,sh,cs,boost=5,target_radical=0)
    assert all((ALL^w).bit_count()==6 and ((ALL^w)>>16).bit_count()==1 for w,_ in z)
    result=dict(schema="11d-frame-H26-real-order-two-metric-lift-v1",
                target_sha256=digest(target),H26_real=enc(z),
                exact_h27_metric_replay=True,rank_distribution=hist,
                scope=("Order t^2 real part with coefficient divided by sqrt(i). "
                       "At boost five and degree 30 the associated spinor is a null gradient. "
                       "No order-two imaginary H24 source is asserted."))
    f=d/"explicit-S2-real-H26-metric.json"
    f.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
    print("Order-two real metric lift:",len(z),"terms in",sum(hist.values()),"tiles.")


if __name__=="__main__":
    main()
