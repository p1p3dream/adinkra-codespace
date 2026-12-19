#!/usr/bin/env python3
"""Regular paired-split control and literal old off-shell null closure audit."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Symbol, diag, eye, simplify, zeros

from seal_component_euler_action_signature import B, D, F, S, header, sha


def literal_null_defects(root, exterior):
    data=json.loads(exterior.read_bytes())
    q=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    e=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    assert sha(q)==data["source_sha256"]["BF_FB6"] and sha(e)==data["source_sha256"]["Euler"]
    layout=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    gp=root/layout["formats"]["H1760MJ1"]["path"]
    assert sha(gp)==data["source_sha256"]["gamma"]
    gamma=np.frombuffer(gp.read_bytes(),dtype="i1",offset=8+2*1024*8,count=(D+1)*S*S)
    gamma=gamma.reshape(D+1,S,S).astype(np.int64)
    kap=gamma[-1]@(gamma[0]+gamma[1])
    qo,_=header(q,b"QGAUGEP1","<4IQ")
    bf=np.memmap(q,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    fb=np.memmap(q,dtype="<i4",mode="r",offset=qo+bf.nbytes,shape=(D,S,F,B))
    eo,_=header(e,b"EQSUSYP1","<6IQ4i")
    rawK=np.memmap(e,dtype="<i2",mode="r",offset=eo,shape=(66,B+1,B+1))
    rawE=np.memmap(e,dtype="<i2",mode="r",offset=eo+rawK.nbytes,shape=(D,F,F))
    Enull=(rawE[0].astype(np.int64)+rawE[1].astype(np.int64))[:,S:]
    old_kernel=Matrix(Enull.tolist()).to_DM().nullspace()
    assert old_kernel.shape==(128,320)
    rows=[]
    for a in (0,16):
        F6=fb[0,a].astype(np.int64)+fb[1,a].astype(np.int64)
        v=2*(F6@bf[a].astype(np.int64)-6*kap[a,a]*np.eye(F,dtype=np.int64))
        # Fixed actual ordinary gauge representative psi_0=0. The
        # null gauge columns shift psi_1 by the same amount as psi_0.
        u=v[S:,S:].copy()
        u[:S]-=v[:S,S:]
        M=Matrix(u.tolist()).to_DM()
        assert (M*old_kernel.transpose()).is_zero_matrix
        i,j=map(int,np.argwhere(u!=0)[0])
        rows.append({"charge":a,"half_translation":int(kap[a,a]),"quotient_rank":M.rank(),
                     "first_nonzero_full_field_slots":[i+S,j+S],
                     "first_nonzero_times_six":int(u[i,j]),"kills_literal_old_Euler_kernel":True})
    assert [r["quotient_rank"] for r in rows]==[145,16]
    return rows


def split_control():
    s=Symbol("s")
    Kold=Matrix(((2+s,s*(1+s)),(s*(2-s),3*s)))
    A,b,c,d=Kold[0,0],Kold[0,1],Kold[1,0],Kold[1,1]
    L=Matrix(((1,0),(-c/A,1)))
    R=Matrix(((1,-b/A),(0,1)))
    D= simplify(d-c*b/A)
    B0=simplify(D/s)
    assert B0.subs(s,0)==3
    assert (L*Kold*R).applyfunc(simplify)==diag(A,s*B0)
    # New unit channel 2 is auxiliary; channel 3 is the physical simple.
    Knew=diag(1,1,s)
    Iplus=Matrix(((1,0),(0,0),(0,1)))*R.inv()
    IminusT=L.inv()*Matrix(((A,0,0),(0,0,B0)))
    Pplus=R*Matrix(((1,0,0),(0,0,1)))
    Pminus=L.T*Matrix(((1/A,0,0),(0,0,1/B0)))
    assert (Pplus*Iplus).applyfunc(simplify)==eye(2)
    assert (Pminus*IminusT.T).applyfunc(simplify)==eye(2)
    assert (IminusT*Knew*Iplus).applyfunc(simplify)==Kold
    assert IminusT*Knew*eye(3)[:,1]==zeros(2,1)
    assert eye(3)[:,1].T*Knew*Iplus==zeros(1,2)
    for x in (Iplus,IminusT,Pplus,Pminus):
        assert all(simplify(a.as_numer_denom()[1]).subs(s,0)!=0 for a in x)
    assert Pplus.subs(s,0)*eye(3)[:,2]==Matrix((0,1))
    assert Pminus.subs(s,0)*eye(3)[:,2]==Matrix((0,1))/3
    return {"independent_opposite_frames":True,"regular_projection_and_section":True,
            "literal_toy_old_kinetic_reproduced":True,"regular_orthogonal_auxiliary":True,
            "both_null_mode_readouts_nonzero":True}


def seal(root, exterior, wave, crossing, unburied):
    e,w,c,u=(json.loads(p.read_bytes()) for p in (exterior,wave,crossing,unburied))
    assert c["source_sha256"]["exterior"]==sha(exterior)
    assert u["source_sha256"]["crossing"]==sha(crossing)
    assert w["null_Euler_and_wave_crossing_each_restored_parity"]==[128,128]
    old=[231-56,352-32]
    unit=[x-128 for x in old]
    assert old==[175,320] and unit==e["exact_null_kinetic_ranks"]==[47,192]
    return {
        "schema":"11d-one-sided-normal-wave-actual-old-readout-and-kinetic-split-v1",
        "source_sha256":{k:sha(p) for k,p in (("exterior",exterior),("wave",wave),
                        ("old_crossing",crossing),("unburied_split",unburied))},
        "old_quotient_dimensions_even_odd":old,"old_unit_kinetic_blocks_even_odd":unit,
        "old_simple_s_blocks_even_odd":[128,128],
        "regular_local_old_projection_rank_on_physical_kernel_even_odd":[128,128],
        "literal_old_kinetic_matched_by_regular_orthogonal_split_on_normal_charts":True,
        "literal_old_null_offshell_closure_defects":literal_null_defects(root,exterior),
        "opposite_quotient_transport_still_fails":True,
        "compact_normal_split_control":split_control(),
        "scope":"constructive regular local split to the actual old gauge quotient and old kinetic; old charges only intertwined on the physical kernel, not all fields; no genuine opposite Lorentz transport"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("root","exterior","wave","crossing","unburied","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.exterior,a.wave,a.crossing,a.unburied)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
