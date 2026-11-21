#!/usr/bin/env python3
"""Compile the exact t^2 literal metric contribution before choosing S2."""
import argparse
from fractions import Fraction as Q
import gzip
import json
from math import lcm
from pathlib import Path

from replay_explicit_high_frame_first_order import dec
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import normalized_inputs,offsets,slots


def contracted(words,den,metric,labels):
    out={}
    for (w,i),x in words.items():
        for (d,j),q in metric[i].items():
            if d>=16 or not w>>d&1:
                continue
            a,b=labels[j]
            u,v=sorted((a or 1,b or 1))
            coeff=16*q
            assert coeff.denominator==1
            add(out,(w^(1<<d),u,v),
                x*int(coeff)*(-1)**((w>>(d+1)).bit_count()+(a==0)+(b==0))*
                (2 if a!=b and u==v else 1))
    return {k:Q(v,16*den) for k,v in out.items()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    o=a.directory/"second-order"
    make=o/"coupled-gpu-expanded"
    source=make/"explicit-S1-for-t2-curvature.json.gz"
    replay=json.loads((make/"explicit-S1-raw-source-replay.json").read_bytes())
    assert replay["expanded_S1_sha256"]==digest(source)
    src=json.loads(gzip.decompress(source.read_bytes()))
    reduced=o/"required-uncurled-t2-potentials.json"
    goal=json.loads(reduced.read_bytes())["targets"]
    _,_,metric,labels,sh,_,_=normalized_inputs(a.root)
    assert not goal["imag"]["h27"]
    hr=dec(src["H28_real"])
    dr=lcm(*(v.denominator for v in hr.values()))
    hi={(w,j):int(s,16) for w,j,s in src["H26_imag"]}
    di=int(src["H26_imag_shared_denominator_hex"],16)
    p27=contracted({k:int(v*dr) for k,v in hr.items()},dr,metric,labels)
    p25=contracted(hi,di,metric,labels)
    h27={k[1:]:v for k,v in dec(goal["real"]["h27"]).items()}
    for k,v in p27.items():
        add(h27,k,-v)
    for tab,degree,sector in ((p25,25,16),(h27,27,1)):
        for w,b,c in tab:
            hole=ALL^w
            assert w.bit_count()==degree
            assert offsets(slots(hole))^sh[b]^sh[c]==sector
            wt=hole.bit_count()-2*(hole>>16).bit_count()-2*(b==1)-2*(c==1)
            assert wt==5
    # Preserve a shared denominator to avoid repeating very long integers.
    a25=lcm(*(v.denominator for v in p25.values()))
    a27=lcm(*(v.denominator for v in h27.values()))
    out=dict(schema="11d-literal-fixed-S1-order-two-metric-correction-targets-v1",
             inherited_expanded_S1_sha256=digest(source),total_uncurled_target_sha256=digest(reduced),
             target_H24_imag_h25_common_denominator_hex=format(a25,"x"),
             target_H24_imag_h25=[[w,b,c,format(int(-v*a25),"x")]
                                  for (w,b,c),v in sorted(p25.items())],
             target_H26_real_h27_common_denominator_hex=format(a27,"x"),
             target_H26_real_h27=[[w,b,c,format(int(v*a27),"x")]
                                  for (w,b,c),v in sorted(h27.items())],
             scope=("The two mandatory metric projection targets for S2, before coupling "
                    "the complex H24 symbol to the order-two gravitino."))
    dst=o/"required-S2-metric-targets.json.gz"
    dst.write_bytes(gzip.compress(json.dumps(out,sort_keys=True,separators=(",",":")).encode(),mtime=0))
    print("Literal S2 metric targets:",len(p25),"imaginary h25;",len(h27),"real h27",flush=True)


if __name__=="__main__":
    main()
