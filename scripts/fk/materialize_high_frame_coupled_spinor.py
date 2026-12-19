#!/usr/bin/env python3
"""Materialize and independently verify exact H26 metric-zero corrections."""
import argparse
from fractions import Fraction as Q
from math import lcm
from pathlib import Path
import json
import subprocess
import tempfile

import numpy as np

from compile_high_frame_first_momentum_head import enc
from seal_corrected_77_vertex_parity import add
from stage_frozen_frame28_top_rarita import ALL,digest
from stage_h26_coupled_symbol_probe import bitmask


def solve(directory, rhs, binary, threads):
    sample=directory/"H26-real-block-sample"
    meta=json.loads((sample/"matrix.json").read_bytes())
    req=json.loads((sample/"requests.json").read_bytes())
    assert meta["stage_sha256"]==digest(sample/"requests.json")
    div=json.loads((sample/"column-divisors.json").read_bytes())
    assert len(div)==len(req["packets"])==meta["columns"]
    existence=json.loads((directory/"literal-first-order-existence-sealed.json").read_bytes())
    mat=sample/"metric-null-v30.i64"
    assert digest(mat)==meta["exact_coefficient_matrix_sha256"]==existence["exact_matrix_sha256"]
    ids=existence["nonzero_1080_minor"]["packet_indices"]
    keys=[(ALL^w,a,s) for w,a,s in meta["target_rows"]]
    n=len(keys)
    assert len(ids)==len(set(ids))==len(set(keys))==n
    piv=np.fromfile(mat,dtype="<i8").reshape(meta["columns"],n)[ids]
    for row in rhs:
        assert set(row)<=set(keys)
    matrix_b=[[Q(row.get(k,0)) for k in keys] for row in rhs]
    dens=[lcm(*(x.denominator for x in v)) for v in matrix_b]
    with tempfile.TemporaryFile(mode="w+") as stream:
        np.savetxt(stream,piv,fmt="%d")
        for vec,d in zip(matrix_b,dens):
            stream.write(" ".join(str(int(x*d)) for x in vec)+"\n")
        stream.seek(0)
        out=subprocess.check_output([binary,str(n),str(len(rhs)),str(threads)],stdin=stream)
    d,*num=map(int,out.split())
    assert d and len(num)==n*len(rhs)
    answers=[]
    for j,dd in enumerate(dens):
        nums=num[n*j:n*(j+1)]
        denom=d*dd
        # Independent big-integer multiplication of the archived GPU coefficients.
        check=[0]*n
        for vec,x in zip(piv,nums):
            if x:
                for k in np.flatnonzero(vec):
                    check[k]+=int(vec[k])*x
        assert all(Q(x,denom)==y for x,y in zip(check,matrix_b[j]))
        source={}
        for idx,x in zip(ids,nums):
            comp,frame=req["packets"][idx]
            word=ALL^bitmask(comp)
            assert word.bit_count()==26 and div[idx]>0
            for i,c in frame:
                add(source,(word,i),Q(c*x,div[idx]*denom))
        answers.append((source,[Q(x,denom) for x in nums]))
    return answers,ids,mat


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("binary",type=Path)
    p.add_argument("--threads",type=int,default=4)
    a=p.parse_args()
    targ=a.directory/"boost-projected/uncurled-correction-targets.json"
    targets=json.loads(targ.read_bytes())
    assert not targets["real"]["h27"] and not targets["imag"]["v30"]
    rhs={(w,i,j):Q(x,y) for o,w,i,j,x,y in targets["real"]["v30"] if o==1}
    assert len(rhs)==1080
    ((source,coeff),),ids,mat=solve(a.directory,[rhs],a.binary,a.threads)
    # For the normalized zero-momentum formula on Hsharp/sqrt(i),
    # h=hsharp and v=-i*Psi23760/(4*23760). The imaginary Hsharp
    # coefficient below therefore gives the requested real v.
    factor=4*23760
    record=dict(schema="11d-high-frame-real-v30-exact-source-correction-v1",
                matrix_sha256=digest(mat),target_sha256=digest(targ),
                coefficients_in_gcd_normalized_pivot_packets=enc({(i,):c for i,c in zip(ids,coeff)}),
                coefficient_convention="t*(real+i*imag)*H_basis/sqrt(i)",
                H26_real=[],H26_imag=enc({k:factor*v for k,v in source.items()}),
                rational_cross_multiplication_equal=True,verified_v30_rows=len(rhs),
                metric_quotient_zero_by_certified_packet_construction=True)
    path=a.directory/"explicit-real-v30-H26.json"
    path.write_text(json.dumps(record,sort_keys=True,indent=2)+"\n")
    print(f"Solved {len(rhs)} rows exactly with {len(source)} expanded frame entries.")


if __name__=="__main__":
    main()
