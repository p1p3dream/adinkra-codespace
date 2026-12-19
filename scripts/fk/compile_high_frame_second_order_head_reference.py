#!/usr/bin/env python3
"""Independent exact reference for the intrinsic t^2 response of the small S0."""
import argparse
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path

from compile_high_frame_first_momentum_head import assemble,enc
from replay_explicit_high_frame_first_order import dec
from stage_frozen_frame28_top_rarita import digest
from stage_h26_coupled_symbol_probe import input_paths
from stage_high_frame_second_order_A3_target import form_quotient
from stage_high_frame_second_order_uncurled_target import vbar


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory
    b=d/"boost-projected"
    h=b/"source-head.json"
    head=json.loads(h.read_bytes())
    f=b/"intrinsic-head-and-Ward-residuals.json.gz"
    assert digest(f)==json.loads((b/"sealed.json").read_bytes())["residual_archive_sha256"]
    old=json.loads(gzip.decompress(f.read_bytes()))
    ch,met,plan=input_paths(a.root)
    assert all(digest(p)==head["input_sha256"][k] for p,k in
               ((ch,"charge"),(met,"metric"),(plan,"plan")))
    cl,metric=(json.loads(p.read_bytes()) for p in (ch,met))
    wire=plan.read_bytes()
    result={}
    for name,phase,aph,vph,hph in (
        ("H28_head","real",Q(1,2),-Q(1,4),Q(-1)),
        ("H30_head","imag",Q(1,4),-Q(1,8),Q(1,2)),
    ):
        den,hm,af,sp,_=assemble(cl,metric,wire,head[name],max_order=2)
        assert not any(k[0]>1 for k in hm)  # metric is a one-charge stencil.
        field={k:Q(v,den)*aph for k,v in af.items()}
        spin={k:Q(v,23760*den)*vph for k,v in sp.items()}
        assert dec(old["A_"+phase])=={k:v for k,v in field.items() if k[0]<2}
        assert dec(old["v_"+phase])=={k:v for k,v in spin.items() if k[0]<2}
        hm_phase="imag" if phase=="real" else "real"
        assert dec(old["h_"+hm_phase])=={k:Q(v,16*den)*hph for k,v in hm.items()}
        ap=form_quotient({k:v for k,v in field.items() if k[0]==2})
        vp=vbar({k:v for k,v in spin.items() if k[0]==2})
        if phase=="imag":
            assert not ap and not vp
        print(f"{name}: order-two form {len(ap)} and spinor {len(vp)} quotient coefficients.",flush=True)
        result[phase]=dict(A=enc(ap),v=enc(vp))
    result=dict(schema="11d-literal-S0-intrinsic-t2-reference-v1",
                source_head_sha256=digest(h),previous_orders_including_raw_h_replayed=True,
                archived_through_first_order_sha256=digest(f),order_two_intrinsic_readout=result)
    path=d/"second-order/S0-intrinsic-t2-reference.json"
    path.write_text(json.dumps(result,sort_keys=True,separators=(",",":"))+"\n")
    print(digest(path),flush=True)


if __name__=="__main__":
    main()
