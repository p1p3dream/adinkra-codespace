#!/usr/bin/env python3
"""A source-level necessary t^2 descendant check, independent of S2."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import gzip
from itertools import combinations
import json
from math import lcm
from pathlib import Path

from compile_high_frame_first_momentum_head import enc
from replay_explicit_high_frame_first_order import dec
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_first_curl import cliff_wedge
from stage_frozen_frame28_top_rarita import ALL,digest,literal_source,scaled_add
from stage_h26_coupled_symbol_probe import bitmask,normalized_inputs,slots


def form_readout_at(word,cols,raw,literal):
    _,_,gc,inv,plan=literal
    by_triple=defaultdict(dict)
    den=lcm(*(x.denominator for x in cols.values()))
    for (w,i),x in cols.items():
        if w&~word:
            continue
        m=word^w
        assert m.bit_count()==3
        u=x.numerator*(den//x.denominator)
        for v,s,z in raw[i]:
            add(by_triple[m],(v,s),u*z)
    out={}
    for m,row in by_triple.items():
        w=word^m
        for f in slots(m):
            for e in slots(m^(1<<f)):
                d,=slots(m^((1<<e)|(1<<f)))
                # Exact descending-standard-Weyl insertion sign, independently
                # evaluated in the original order f, e, d.
                phase=1
                u=w
                for label in (f,e,d):
                    phase*=(-1)**((u>>(label+1)).bit_count())
                    u|=1<<label
                assert u==word
                for form,kind,k,l,v,axis,c in plan:
                    if form&3:
                        continue
                    assert kind==0 and axis==11
                    d0,z=gc(k,e)
                    if d!=d0:
                        continue
                    s,x=inv(l)[f]
                    if val:=row.get((v,s),0):
                        add(out,form,2*c*z*x*phase*val)
    return {k:Q(x,den) for k,x in out.items()}


def w2(g,v):
    return cliff_wedge(g,cliff_wedge(g,v))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("directory",type=Path)
    a=p.parse_args()
    d=a.directory
    b=d/"boost-projected"
    source=d/"explicit-first-order-rational-S1.json"
    s=json.loads(source.read_bytes())
    assert s["exact_uncurled_forward_and_reverse_replay"]
    res=b/"intrinsic-head-and-Ward-residuals.json.gz"
    assert digest(res)==json.loads((b/"sealed.json").read_bytes())["residual_archive_sha256"]
    f=json.loads(gzip.decompress(res.read_bytes()))
    cl,raw,_,_,_,_,wire=normalized_inputs(a.root)
    literal=literal_source(cl,wire)
    g,ci=literal[:2]
    a_head=dec(f["A_real"])
    v0={(1<<i,sp):x for (o,w,i,sp),x in dec(f["v_real"]).items() if o==0 and w==ALL}
    want={key:x/2 for key,x in w2(g,v0).items() if not key[0]&3}
    got={}
    for (o,w,m),z in a_head.items():
        if o==0 and not m&3:
            a0,=slots(ALL^w)
            d0,sg=ci[a0]
            add(got,(m,d0),sg*z*(-1)**((w>>(a0+1)).bit_count()))
    assert got==want and got
    v1=defaultdict(dict)
    targets=b/"uncurled-correction-targets.json"
    assert s["target_sha256"]==digest(targets)
    t=json.loads(targets.read_bytes())["real"]["v30"]
    for (o,w,i,sp),x in list(dec(f["v_real"]).items())+list(dec(t).items()):
        if o==1 and i>=2:
            assert w.bit_count()==30
            add(v1[w],(1<<i,sp),x)
    h=dec(s["H26_imag"])
    rows=[]
    bad=0
    # A single failed transverse row is enough to reject this fixed S0,S1.
    # Use two-hole words in canonical order and one active insertion per
    # chosen three-hole mask, checking 84 form components per word.
    seen=set()
    for inp,v in sorted(v1.items()):
        if not v:
            continue
        for a0 in slots(inp&65535):
            w=inp^(1<<a0)
            if w in seen:
                continue
            seen.add(w)
            alpha,sg=ci[a0]
            read=form_readout_at(w,h,raw,literal)
            # H/Sqrt(i) with an imaginary coefficient contributes
            # i*i/2 to the normalized A form.
            actual={m:x for (o,word,m),x in a_head.items() if o==1 and word==w and not m&3}
            scaled_add(actual,read,-Q(1,2))
            signed=sg*(-1)**((w>>(a0+1)).bit_count())
            target={m:x/2 for (m,q),x in w2(g,v).items() if q==alpha and not m&3}
            for seq in combinations(range(2,11),3):
                m=bitmask(seq)
                readout=signed*actual.get(m,0)
                required=target.get(m,0)
                if readout!=required:
                    bad+=1
                    rows.append(dict(output_word=inp,form=m,raw_charge=a0,transported_spinor=alpha,
                                     actual=enc({():readout})[0],required=enc({():required})[0]))
            if bad or len(seen)>=4:
                break
        if bad or len(seen)>=4:
            break
    assert seen
    record=dict(schema="11d-explicit-null-t2-descendant-necessary-screen-v1",
                exact_S1_sha256=digest(source),S0_compiled_sha256=digest(res),
                order_t_full_transverse_normalization_replayed=True,
                transverse_rows_tested=len(seen)*84,nonzero_rows=len(rows),failed_rows=rows,
                scope=("Order t^2 in C^-1 d G4 - W^2 R_v/2 with p=t*n. "
                       "The tested output contains the inserted label; a d_1 contraction would remove it. "
                       "A nonzero row excludes extending this exact S0,S1 by any S2, not changing S1 in its kernel."))
    path=d/"explicit-S1-t2-descendant-screen.json"
    path.write_text(json.dumps(record,sort_keys=True,indent=2)+"\n")
    print(f"{len(rows)} nonzero rows among {len(seen)*84}; S2 cannot change this block.")


if __name__=="__main__":
    main()
