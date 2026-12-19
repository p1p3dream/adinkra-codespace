#!/usr/bin/env python3
"""Extract the exact A27 descendant prerequisite for one more null order."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import gzip
from itertools import combinations
import json
from pathlib import Path

from compile_high_frame_first_momentum_head import enc
from probe_high_frame_second_order_descendant import w2
from replay_explicit_high_frame_first_order import dec
from reconstruct_high_frame_source_head import gxor
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_first_curl import rarita,wedge
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import normalized_inputs,offsets,slots
from stage_high_frame_first_uncurled_correction import inverse_insertions
from stage_high_frame_second_order_A3_target import form_quotient
from stage_high_frame_second_order_uncurled_target import d1,known_order_one


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory/"second-order"
    t=d/"required-uncurled-t2-potentials.json"
    ar=d/"required-H26-A29.json"
    rf=a.directory/"boost-projected/intrinsic-head-and-Ward-residuals.json.gz"
    tf=a.directory/"boost-projected/uncurled-correction-targets.json"
    source=json.loads(t.read_bytes())
    assert source["exact_t_squared_uncurled_forward_and_reverse_reinsertion"]
    assert source["second_curled_A29_target_sha256"]==digest(ar)
    assert source["source_head_intrinsic_sha256"]==digest(rf)
    assert source["first_gravity_targets_sha256"]==digest(tf)
    first=known_order_one(json.loads(gzip.decompress(rf.read_bytes())),
                          json.loads(tf.read_bytes()),json.loads(ar.read_bytes()))
    cl,_,_,_,sh,cs,_=normalized_inputs(a.root)
    g=cl["gamma_columns"]
    ci={s:(i,z) for i,(s,z) in enumerate(cl["C_inverse_columns"])}
    stages={}
    for phase,(_,a1,_) in first.items():
        residual={k:-x for k,x in d1(a1).items()}
        v=dec(source["targets"][phase]["v28"])
        wordspin=defaultdict(dict)
        for (order,w,a,s),x in v.items():
            assert order==2 and a>=2
            wordspin[w][1<<a,s]=x
            q={(1<<a,s):x}
            for (m,sp),v0 in w2(g,q).items():
                i,z=ci[sp]
                for (tt,k,j),y in form_quotient({(order,w,m):Q(z,2)*v0}).items():
                    add(residual,(tt,k,i,j),y)
        assert all(not rarita(g,wedge((0,1),psi)) for psi in wordspin.values())
        fields=inverse_insertions(residual,27,2)
        assert all((ALL^w)<65536 and not m&3 and
                   offsets(slots(ALL^w))^gxor(m,sh)==(16^cs) for _,w,m in fields)
        stages[phase]=dict(exact_insertion_rows=len(residual),A27=enc(fields),
                           null_Rarita_Euler_words_checked=len(wordspin))
    assert stages["real"]["A27"] and not stages["imag"]["A27"]
    forms=[sum(1<<a for a in y) for y in combinations(range(2,11),3)]
    keys=[(ALL^sum(1<<d for d in x),m) for x in combinations(range(16),5) for m in forms
          if offsets(x)^gxor(m,sh)==(16^cs)]
    stage=dict(schema="11d-required-total-A27-for-order-three-descendant-v1",
               exact_second_uncurled_target_sha256=digest(t),exact_second_curled_target_sha256=digest(ar),
               projected_complete_sector_dimension=len(keys),target=stages,
               scope="Total t^2 A27 needed for the t^3 curvature descendant. Not a literal S2 or full order-three solution.")
    f=d/"third-order-required-total-A27.json"
    f.write_text(json.dumps(stage,sort_keys=True,separators=(",",":"))+"\n")
    print("Order-three descendant target:",len(stages["real"]["A27"]),"/",len(keys),
          "A27 coordinates;",stages["real"]["exact_insertion_rows"],"exact reinsertion rows.")


if __name__=="__main__":
    main()
