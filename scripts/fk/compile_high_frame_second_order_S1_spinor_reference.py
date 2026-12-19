#!/usr/bin/env python3
"""Independent integer reference for the momentum-linear S1 gravitino response."""
import argparse
import gzip
import json
from pathlib import Path

from compile_high_frame_first_momentum_head import assemble
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import input_paths,offsets,slots


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory/"second-order"
    o=d/"coupled-gpu-expanded"
    source=o/"explicit-S1-for-t2-curvature.json.gz"
    seal=json.loads((o/"explicit-S1-raw-source-replay.json").read_bytes())
    assert seal["expanded_S1_sha256"]==digest(source)
    s=json.loads(gzip.decompress(source.read_bytes()))
    den=int(s["H26_imag_shared_denominator_hex"],16)
    fixture=input_paths(a.root)
    cl,met=[json.loads(p.read_bytes()) for p in fixture[:2]]
    wire=fixture[2].read_bytes()
    norm,_,_,v,_=assemble(cl,met,wire,[(w,i,int(h,16),den) for w,i,h in s["H26_imag"]])
    assert den%norm==0
    raw={}
    for (order,w,a,j),c in v.items():
        if order==1:
            add(raw,(w,a or 1,j),-c if a==0 else c)
    shifts=[z[0][0] for z in cl["gamma_columns"]]
    assert all(w.bit_count()==28 and a>=2 and s>=16 and not (ALL^w)>>16 and
               offsets(slots(ALL^w))^shifts[a]^s==16 for w,a,s in raw)
    # The real H28 packet produces only imaginary degree-30 v at this
    # momentum order. At boost five that band has zero quotient.
    record=dict(schema="11d-literal-S1-intrinsic-real-v28-reference-v1",
                expanded_S1_sha256=digest(source),fixt_sha256={p.name:digest(p) for p in fixture},
                v28_intrinsic_real_common_denominator_hex=format(4*23760*norm,"x"),
                v28_intrinsic_real_coefficients=[[w,a,j,format(n,"x")]
                                                for (w,a,j),n in sorted(raw.items())],
                exact_reference_includes_active_PBW_repetitions_and_explicit_pD=True)
    f=d/"S1-intrinsic-t2-v28-reference.json.gz"
    f.write_bytes(gzip.compress(json.dumps(record,sort_keys=True,separators=(",",":")).encode(),mtime=0))
    print("Order-two intrinsic S1 v28:",len(raw),"exact real quotient coordinates.",flush=True)


if __name__=="__main__":
    main()
