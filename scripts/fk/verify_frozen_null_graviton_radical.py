#!/usr/bin/env python3
"""Exact first-radical compatibility of the transverse Einstein head."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from math import lcm
import json
from pathlib import Path

import numpy as np

from probe_frozen_null_next_frame_hook import exact_raw_metric_columns,load_rows
from solve_descendant_prolongations import add,axpy,dense_minor_value
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_graviton_hook import apply_active,metric_head
from verify_frozen_null_lowest_frame_hook import hook_rows,replay

P=65537
I=256
PAR=np.array([(-1)**m.bit_count() for m in range(256)],dtype=np.int64)


def calculate(root):
    _,data,cl,_,_,La,_,H,_,den=metric_head(root)
    hp=int(np.abs(H).max())
    sp,L,hook,metric=load_rows(root,derivatives=32)
    assert L==La and len(L)==144
    wf=root/"physical-dual-typed-first-local-gauge-20261119"/"null-lowest-frame-hook-20261119.json"
    wrc=json.loads(wf.read_bytes())
    ws=wrc["isolated_derivatives"]
    ords=wrc["lowest_frame_basis_ordinals"]
    assert wrc["input_sha256"]["hook_operands"]==sha(sp["hooks"])
    low,_=hook_rows(sp["hooks"],ords,derivatives=32)
    replay([{k:v for k,v in r.items() if k<256} for r in low],ws,ords)
    rhs={}
    for s,w in enumerate(ws):
        row={}
        for j,n,d in w["rows"]:
            axpy(row,hook[j],Q(n,d))
        rhs[s]={k:v for k,v in row.items() if k>=16*144}
        assert all(k<32*144 for k in rhs[s])
    nd=lcm(*(v.denominator for r in rhs.values() for v in r.values()))
    U=np.zeros((16,16,256,2),dtype=np.int64) # omitted derivative r; low frame s
    for s,w in enumerate(ws):
        X=np.zeros((16,256,2),dtype=np.int64)
        bound=0
        for k,v in rhs[s].items():
            d,j=divmod(k,144)
            a=int(v*nd)
            bound+=abs(a)*hp
            assert bound<2**63
            X[d-16]+=a*H[j]
        e=w["left_active_D"]
        for r in range(16):
            U[r,s]=apply_active(-PAR[:,None]*X[r],e)
    ua=np.array([[[apply_active(f,d) for f in r] for r in U] for d in range(16)])
    up=int(np.abs(U).max())
    metr_low=[{} for _ in range(66)]
    direct=list(exact_raw_metric_columns(cl,data["geometry"]))
    for s,ordinal in enumerate(ords):
        for (d,j),v in direct[ordinal].items():
            add(metr_low[j],16*d+s,v)

    def residual(middle,lowest):
        fact=lcm(*(Q(c).denominator for r in (middle,lowest) for c in r.values()))
        acc=np.zeros((16,256,2),dtype=np.int64)
        bd=0
        for k,c in middle.items():
            d,j=divmod(k,144)
            if not 16<=d<32:
                continue
            a=int(c*fact)*nd
            bd+=abs(a)*hp
            assert bd<2**63
            acc[d-16]+=a*PAR[:,None]*H[j]
        for k,c in lowest.items():
            d,j=divmod(k,16)
            if d>=16:
                continue
            a=int(c*fact)
            bd+=abs(a)*up
            assert bd<2**63
            acc+=a*ua[d,:,j,:,:]
        return acc,fact*nd*den

    rows=[]
    piv={}
    probes=[("h",j,m,q) for j,(m,q) in enumerate(zip(metric,metr_low,strict=True))]
    probes += [("hook",j,m,q) for j,(m,q) in enumerate(zip(hook,low,strict=True))]
    for sector,j,m,q in probes:
        val,scale=residual(m,q)
        assert scale%P
        for i,z in enumerate(val.transpose(1,0,2)):
            x=(z[:,0]+I*z[:,1])%P
            for k in range(16):
                c=int(x[k])
                if not c:
                    continue
                if k in piv:
                    x[k:]=(x[k:]-c*piv[k])%P
                else:
                    piv[k]=x[k:]*pow(c,-1,P)%P
                    rows.append({"sector":sector,"row":j,"fock_state":i,"gaussian_row_numerators":z.tolist(),
                                 "common_denominator":scale})
                    break
            if len(piv)==16:
                break
        if len(piv)==16:
            break
    rr=[{i:int(re+I*im)%P for i,(re,im) in enumerate(r["gaussian_row_numerators"])} for r in rows]
    det=dense_minor_value(rr,range(16),range(16),P) if len(rows)==16 else None
    assert len(rows)<16 or det
    # Independently replay the selected output coefficients without the
    # batched Fock arrays or the compiled low-frame correction.
    for selected in rows:
        assert selected["sector"]=="h"
        j=selected["row"]
        m=selected["fock_state"]
        scale=selected["common_denominator"]
        for r,value in enumerate(selected["gaussian_row_numerators"]):
            real,imag=Q(0),Q(0)
            for cell,c in metric[j].items():
                d,h=divmod(cell,144)
                if d==16+r:
                    v=Q(c,int(den))*(-1)**m.bit_count()
                    real+=v*int(H[h,m,0])
                    imag+=v*int(H[h,m,1])
            for cell,c in metr_low[j].items():
                d,s=divmod(cell,16)
                if d>=16:
                    continue
                n,x=derivative(d,m)
                t,y=derivative(ws[s]["left_active_D"],n)
                z=mul(x,y)
                sg=(-1)**(t.bit_count()+1)
                for row,num,dd in ws[s]["rows"]:
                    for hc,k in hook[row].items():
                        e,h=divmod(hc,144)
                        if e!=16+r:
                            continue
                        f=Q(c)*Q(num,dd)*Q(k,den)*sg
                        zr,zi=mul(z,tuple(map(int,H[h,t])))
                        real+=f*zr
                        imag+=f*zi
            assert [scale*real,scale*imag]==value
    return {"exact_obstruction_rank_lower_bound":len(rows),"minor_determinant_mod_65537":det,
            "modular_root_of_minus_one":I,"correction_forced_by_lowest_hook_unit_rows":True,
            "independent_uncollected_Gaussian_word_coefficients_replayed":16*len(rows),
            "raw_metric_component_labels":data["geometry"]["h_component_labels"],
            "literal_metric_and_hook_input_sha256":{k:sha(v) for k,v in {**sp,"lowest":wf}.items()},
            "signed_correction_numerator_bound":up,"forced_correction_coefficient_denominator":nd,
            "selected_original_output_rows":rows}


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("results",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    out=calculate(a.results)
    out["schema"]="11d-frozen-transverse-graviton-first-radical-v1"
    a.output.write_text(json.dumps(out,indent=2)+"\n")
    print({k:v for k,v in out.items() if k!="selected_original_output_rows"})


if __name__=="__main__":
    main()
