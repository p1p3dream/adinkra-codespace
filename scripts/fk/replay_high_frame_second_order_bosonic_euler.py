#!/usr/bin/env python3
"""Check uncoupled bosonic Euler coefficients at order t^2 on the literal head."""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

from replay_explicit_high_frame_first_order import dec
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_first_curl import wedge
from stage_frozen_frame28_top_rarita import digest
from verify_component_curvature_chart import METRIC_INDEX,metric_readout,riemann


def contract_n(z):
    q={}
    for (mask,s),c in z.items():
        for a,sg in ((0,-1),(1,1)):
            if mask>>a&1:
                add(q,(mask^(1<<a),s),sg*c*(-1)**((mask&((1<<a)-1)).bit_count()))
    return q


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory
    b=d/"boost-projected"
    f=b/"intrinsic-head-and-Ward-residuals.json.gz"
    assert digest(f)==json.loads((b/"sealed.json").read_bytes())["residual_archive_sha256"]
    data=json.loads(gzip.decompress(f.read_bytes()))
    n=(1,1)+(0,)*9
    probe_metric=(1,)+(0,)*10
    assert metric_readout(riemann(n,{METRIC_INDEX[2,2]:1}),probe_metric)
    counts={}
    for phase in ("real","imag"):
        hm=defaultdict(dict)
        av=defaultdict(dict)
        for (o,w,i,j),v in dec(data["h_"+phase]).items():
            if o==0:
                hm[w][METRIC_INDEX[i,j]]=v
        for (o,w,mask),v in dec(data["A_"+phase]).items():
            if o==0:
                av[w][mask,0]=v
        used=[0,0]
        for h in hm.values():
            R=riemann(n,h)
            used[0]+=bool(R)
            ric={}
            for i in range(11):
                ei=tuple(int(i==j) for j in range(11))
                for k,x in metric_readout(R,ei).items():
                    add(ric,k,(-x if i==0 else x))
            assert not ric
        for form in av.values():
            G=wedge((0,1),form)
            used[1]+=bool(G)
            assert not contract_n(G)
        counts[phase]={"metric_words":len(hm),"nonzero_riemann_words":used[0],
                       "A3_words":len(av),"nonzero_four_form_words":used[1]}
    assert counts["real"]["nonzero_riemann_words"] and counts["real"]["nonzero_four_form_words"]
    r=dict(schema="11d-literal-null-head-order-two-bosonic-euler-v1",
           intrinsic_source_head_sha256=digest(f),exact_Einstein_and_Maxwell_zero=True,
           per_phase_counts=counts,
           scope="At p=t*n, the t^2 bosonic Euler rows depend only on S0. This is independent of the t^2 descendant and full uncurled laws.")
    (d/"second-order/ordinary-bosonic-head-Euler.json").write_text(json.dumps(r,sort_keys=True,indent=2)+"\n")
    print(counts)


if __name__=="__main__":
    main()
