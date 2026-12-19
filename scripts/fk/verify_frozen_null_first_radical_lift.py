#!/usr/bin/env python3
"""Independently replay the finite no-lift minor for the first radical."""

import argparse
from fractions import Fraction as Q
import json
from math import lcm
from pathlib import Path

import numpy as np

from evaluate_frozen_null_next_frame_potentials import bases
from probe_frozen_null_next_frame_hook import load_rows
from solve_descendant_prolongations import add, dense_minor_value
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("basis",type=Path)
    p.add_argument("screen",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    geo=a.results/"physical-dual-typed-first-local-gauge-20261119"
    wf=geo/"null-lowest-frame-hook-20261119.json"
    witness=json.loads(wf.read_bytes())
    screen=json.loads(a.screen.read_bytes())
    assert screen["status"]=="complete_exclusion" and screen["basis_sha256"]==sha(a.basis)
    assert screen["obstruction_rank_lower_bound"]==257
    files,labels,hook,metric=load_rows(a.results,derivatives=32)
    assert witness["input_sha256"]["hook_operands"]==sha(files["hooks"])
    assert screen["input_sha256"]=={k:sha(v) for k,v in {**files,"lowest_frame_witness":wf}.items()}
    bank=json.loads(files["metric"].read_bytes())
    basis=json.loads(a.basis.read_bytes())
    assert basis["frame_labels"]==[list(x) for x in labels]
    data,modes=bases(basis)
    h=np.zeros((144,256,257,2),dtype=np.int64)
    for j,array in enumerate(data):
        m,seed,x,y=array
        h[j,m,seed,0]=x
        h[j,m,seed,1]=y

    # Compile only the equations used in the minor. All selected output
    # rows here are metric rows; the original hooks force the correction.
    rad=16
    B={}
    for s,w in enumerate(witness["isolated_derivatives"]):
        br={}
        for i,c,d in w["rows"]:
            for k,x in hook[i].items():
                r,j=divmod(k,144)
                if r==rad:
                    add(br,j,Q(c,d)*x)
        B[s]=br
    factor=screen["forced_correction_denominator"]
    assert factor==48
    selected=screen["selected_submatrix_rows"]
    row_ids=set()
    result=[]
    eps=screen["i"]
    prime=screen["modular_prime"]
    compiled={}
    assert eps*eps%prime==prime-1
    for spec,m,j,c,recorded in selected:
        assert spec[0]==1 and spec[2]==rad-16 and len(spec)==3
        row=spec[1]-len(hook)
        assert 0<=row<66 and 0<=m<256 and 0<=j<257
        assert (row,m) not in row_ids
        row_ids.add((row,m))
        if row not in compiled:
            # Low frame H^{0}=H^{1}; use the exact native metric source
            # columns on its 16 free coordinates, not staged residuals.
            L={}
            for s,k in enumerate(witness["lowest_frame_basis_ordinals"]):
                for d,t,(rr,rd,im,id_) in bank["typed_H_columns"][k]:
                    assert rr==0
                    if t==row and d<16:
                        add(L,(d,s),Q(im,id_))
            M={k%144:x for k,x in metric[row].items() if k//144==rad}
            d=lcm(*(v.denominator for v in L.values()),*(v.denominator for v in M.values()))
            compiled[row]=(L,M,d)
        L,M,den=compiled[row]
        y=np.zeros((257,2),dtype=np.int64)
        bound=0
        for (d,s),c in L.items():
            m1,z=derivative(d,m)
            e=witness["isolated_derivatives"][s]["left_active_D"]
            m2,u=derivative(e,m1)
            r,i=mul(z,u)
            sign=(-1)**(1+m2.bit_count())
            for k,x in B[s].items():
                f=factor*den*sign*c*x
                assert f.denominator==1
                f=int(f)
                bound+=abs(f)*int(np.abs(h[k,m2]).max())
                hr,hi=h[k,m2].T
                y[:,0]+=f*(r*hr-i*hi)
                y[:,1]+=f*(i*hr+r*hi)
        for k,x in M.items():
            f=factor*den*(-1)**m.bit_count()*x
            assert f.denominator==1
            f=int(f)
            bound+=abs(f)*int(np.abs(h[k,m]).max())
            y+=f*h[k,m]
        assert bound<2**63
        assert y.tolist()==recorded
        mod=(y[:,0]+eps*y[:,1])%prime
        result.append({i:int(x) for i,x in enumerate(mod) if x})
    assert len(result)==257
    indices=list(range(257))
    det=dense_minor_value(result,indices,indices,prime)
    assert det
    out={
        "schema":"11d-frozen-null-first-radical-no-lift-v1",
        "input_sha256":{"active_kernel":sha(a.basis),"screen":sha(a.screen),
                        "lowest_frame":sha(wf),**{k:sha(v) for k,v in files.items()}},
        "radical_raw_index":rad,
        "metric_chart_coordinates":{
            str(k):{"indices":bank["h_component_labels"][k],
                    "selected_Fock_rows":sum(t==k for t,m in row_ids)}
            for k in sorted(compiled)
        },
        "all_selected_gaussian_entries_replayed":257**2,
        "modular_prime":prime,"sqrt_minus_one":eps,"nonzero_determinant":det,
        "full_obstruction_rank_Qi":257,
        "scope":"Strict source grade -1 at the reference null momentum, with literal metric and both hooks zero. The first exterior radical band already rules out every nonzero reduced head. No claim on arbitrary higher total boost grades.",
    }
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))


if __name__=="__main__":
    main()
