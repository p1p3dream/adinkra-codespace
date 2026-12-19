#!/usr/bin/env python3
"""Extract the entire t^2 descendant prerequisite as an exact A29 target."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
import gzip
import json
from pathlib import Path

from compile_high_frame_first_momentum_head import enc
from probe_high_frame_second_order_descendant import w2
from replay_explicit_high_frame_first_order import dec,qv
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_first_curl import rarita,wedge
from stage_frozen_frame28_top_rarita import ALL,digest,scaled_add
from stage_h26_coupled_symbol_probe import bitmask,normalized_inputs,offsets,slots
from stage_high_frame_first_uncurled_correction import inverse_insertions
from reconstruct_high_frame_source_head import gxor


def form_quotient(z):
    out={}
    for (o,w,m),x in z.items():
        if m&3==3:
            continue
        if m&1:
            add(out,(o,w,(m^1)|2),-x)
        else:
            add(out,(o,w,m),x)
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory
    b=d/"boost-projected"
    cl,_,_,_,sh,cs,_=normalized_inputs(a.root)
    g=cl["gamma_columns"]
    untransport={s:(d,z) for d,(s,z) in enumerate(cl["C_inverse_columns"])}
    res=b/"intrinsic-head-and-Ward-residuals.json.gz"
    assert digest(res)==json.loads((b/"sealed.json").read_bytes())["residual_archive_sha256"]
    f=json.loads(gzip.decompress(res.read_bytes()))
    target=b/"uncurled-correction-targets.json"
    stage=json.loads((b/"correction-stage.json").read_bytes())
    assert digest(target)==stage["matrix_targets_sha256"]
    c=json.loads(target.read_bytes())
    assert not c["imag"]["v30"]
    v1=defaultdict(dict)
    for phase in ("real","imag"):
        x={(w,i,s):z for (o,w,i,s),z in dec(f["v_"+phase]).items() if o==1}
        for (o,w,i,s),z in dec(c[phase]["v30"]).items():
            assert o==1
            add(x,(w,i,s),z)
        y=qv(x)
        if phase=="imag":
            assert not y
        for (w,i,s),z in y.items():
            assert w.bit_count()==30 and i>=2
            v1[w][1<<i,s]=z
    assert all(not rarita(g,wedge((0,1),v)) for v in v1.values())
    a_by=defaultdict(dict)
    ar=form_quotient(dec(f["A_real"]))
    for (o,w,m),v in ar.items():
        assert not m&3
        assert w.bit_count()==31-2*o
        a_by[o][w,m]=v
    assert not form_quotient(dec(f["A_imag"]))
    # p^2-order descendant after removing the already replayed first-order
    # equation: exterior d0 of A1 = untransported W^2 v1/2 - d1 of A0.
    # Work in the actual three-form quotient *after* Clifford wedge.
    rhs={}
    for w,v in v1.items():
        a3=w2(g,v)
        for (m,s),z in a3.items():
            q,sg=untransport[s]
            add(rhs,(1,w,q,m),sg*z/2)
    projected={}
    for (o,w,q,m),z in rhs.items():
        for (o1,w1,m1),val in form_quotient({(o,w,m):z}).items():
            add(projected,(o1,w1,q,m1),val)
    rhs=projected
    for (w,m),v in a_by[0].items():
        for q in slots(w&65535):
            add(rhs,(1,w^(1<<q),q,m),-v*(-1)**((w>>(q+1)).bit_count()))
    total=inverse_insertions(rhs,29)
    demand={}
    for (o,w,m),v in total.items():
        assert o==1 and not m&3 and not (ALL^w)>>16
        add(demand,(w,m),v)
    for k,v in a_by[1].items():
        add(demand,k,-v)
    # H26_imag multiplies the literal sharp cubic output by -1/2.
    demanded_sharp={k:-2*v for k,v in demand.items()}
    sectors={offsets(slots(ALL^w))^gxor(m,sh) for w,m in demanded_sharp}
    assert sectors=={16^cs},(sectors,cs)
    forms=[bitmask(x) for x in combinations(range(2,11),3)]
    coords=[(ALL^bitmask(w),m) for w in combinations(range(16),3) for m in forms
            if offsets(w)^gxor(m,sh)==16^cs]
    assert set(demanded_sharp)<=set(coords)
    out=dict(schema="11d-high-frame-full-A29-second-order-descendant-rhs-v1",
             intrinsic_first_order_sha256=digest(res),first_gravity_targets_sha256=digest(target),
             exact_reinsertion=True,order_two_rarita_euler_zero_for_forced_v30=True,
             forced_v30_words=len(v1),three_form_exterior_insertion_rows=len(rhs),
             projected_A29_target_nonzero_cells=len(total),
             required_H26_sharp_A29=enc(demanded_sharp),
             complete_transverse_coordinates_in_raw_A3_XOR_sector=sorted(coords),
             raw_A3_XOR_sector=16^cs,transported_XOR_sector=16,
             scope="Target for a coupled H26 solve at fixed S0. Necessary for the t^2 descendant, not the full order-two Ward solve.")
    path=d/"second-order/required-H26-A29.json"
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out,sort_keys=True,separators=(",",":"))+"\n")
    print(f"Rarita Euler zero; exact A29 reinsertion on {len(rhs)} rows; "
          f"{len(demanded_sharp)}/{len(coords)} literal sharp A29 cells required.")


if __name__=="__main__":
    main()
