#!/usr/bin/env python3
"""Construct S1 meeting the second-order curled constraints by an exact solve."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
import gzip
import json
from math import lcm
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from materialize_high_frame_metric_tiles import apply_metric
from replay_explicit_high_frame_first_order import dec
from seal_corrected_77_vertex_parity import add
from seal_high_frame_second_order_curvature import matrix
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import bitmask,normalized_inputs


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("root","directory","matrix_directory","binary"):
        p.add_argument(k,type=Path)
    p.add_argument("--threads",type=int,default=8)
    a=p.parse_args()
    d,o=a.directory,a.matrix_directory
    m=json.loads((o/"matrix.json").read_bytes())
    st=json.loads((o/"stage.json").read_bytes())
    assert digest(o/"stage.json")==m["source_sha256"]
    n=m["nrows"]
    data,rows,starts,ds=matrix(o,m)
    seal=o/"second-order-curvature-existence-sealed.json"
    proof=json.loads(seal.read_bytes())
    assert proof["exact_matrix_sha256"]==digest(o/"matrix.json")
    piv=proof["rank_proofs"]["257"]["pivot_ids"]
    assert len(piv)==len(set(piv))==n
    rhsf=o/"exact-rhs.json"
    assert digest(rhsf)==m["exact_rhs_sha256"]
    rhs=dec(json.loads(rhsf.read_bytes()))
    dd=lcm(*(v.denominator for v in rhs.values()))
    b=[int(rhs.get((i,),0)*dd) for i in range(n)]
    print(f"Stage {n}x{n} original sparse integer minor, RHS denominator has {dd.bit_length()} bits.",flush=True)
    # Only this controlled local integer IO accepts long base-10 strings.
    import sys
    sys.set_int_max_str_digits(0)
    with tempfile.TemporaryFile(mode="w+") as t:
        for blk in range(0,n,64):
            ids=piv[blk:blk+64]
            z=np.zeros((len(ids),n),dtype="<i8")
            for j,i in enumerate(ids):
                l,r=starts[i:i+2]
                z[j,rows[l:r]]=data[l:r]
            np.savetxt(t,z,fmt="%d")
        t.write(" ".join(map(str,b))+"\n")
        t.seek(0)
        d0,*numerators=map(int,subprocess.check_output([a.binary,str(n),"1",str(a.threads)],stdin=t).split())
    assert d0 and len(numerators)==n
    print("Dixon solve and FLINT cross multiplication completed.",flush=True)
    vb=[0]*n
    for i,x in zip(piv,numerators):
        l,r=starts[i:i+2]
        for row,w in zip(rows[l:r],data[l:r]):
            vb[int(row)]+=int(w)*x
    assert vb==[q*d0 for q in b]
    denom=dd*d0
    tile=d/"explicit-uncoupled-metric-H26-H28.json"
    assert digest(tile)==st["metric_seed_sha256"]
    expected=d/"boost-projected/uncurled-correction-targets.json"
    z=json.loads(tile.read_bytes())
    total=dec(z["H26_imag"])
    # One common denominator keeps both assembly and serialization compact.
    total_den=lcm(*(v.denominator for v in total.values()),*(denom*int(ds[i]) for i in piv))
    counts=defaultdict(int)
    for k,v in total.items():
        counts[k]+=v.numerator*(total_den//v.denominator)
    for i,x in zip(piv,numerators):
        labels,packet=st["packets"][i]
        word=ALL^bitmask(labels)
        y=x*(total_den//(denom*int(ds[i])))
        for j,w in packet:
            counts[word,j]+=w*y
    total={k:Q(v,total_den) for k,v in counts.items() if v}
    _,_,met,labels,_,_,_=normalized_inputs(a.root)
    lit=json.loads(expected.read_bytes())
    assert z["target_sha256"]==digest(expected)
    assert apply_metric(total,met,labels)=={k[1:]:v for k,v in dec(lit["imag"]["h27"]).items()}
    print(f"Verified exact target with {len(total)} H26 terms. Writing compressed representative.",flush=True)
    out=dict(schema="11d-explicit-first-source-for-t2-curvature-v1",
             coefficient_convention="t*(real+i*imag)*H_basis/sqrt(i); H26_imag numerators in hex over shared denominator",
             H26_imag_shared_denominator_hex=format(total_den,"x"),
             H26_imag=[[w,j,format(v,"x")] for (w,j),v in sorted(counts.items()) if v],
             H28_real=z["H28_real"],scale_zero=True,
             coefficient_matrix_sha256=digest(o/"exact-source-column-csc.npz"),
             exact_second_order_curvature_seal_sha256=digest(seal),
             normalized_pivot_coefficient_common_denominator_hex=format(denom,"x"),
             normalized_pivot_coefficients=[[i,format(x,"x")] for i,x in zip(piv,numerators) if x],
             independent_integer_rhs_replay=True,literal_exact_quotient_metric_replay=True,
             scope="Matched h27,v30,A29 at fixed S0. This leaves the S2 uncurled equations to solve.")
    of=o/"explicit-S1-for-t2-curvature.json.gz"
    with of.open("wb") as f:
        with gzip.GzipFile(fileobj=f,mode="wb",mtime=0,filename="") as gz:
            gz.write(json.dumps(out,sort_keys=True,separators=(",",":")).encode())
    print("Archived",of,digest(of),flush=True)


if __name__=="__main__":
    main()
