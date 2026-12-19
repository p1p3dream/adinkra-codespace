#!/usr/bin/env python3
"""Binary Ward chain homotopy and ordinary old equation-torsion control."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from sympy import Matrix, Symbol, diag, eye, zeros

from seal_component_euler_action_signature import B,D,F,PAIRS,S,header,sha


def literal_chain(root, exterior, signature, readout):
    f=root/"results/component_fermion_closure_euler_homotopy_v1/device.json.bin"
    e=root/"results/component_susy_euler_polynomial_v1/device.json.bin"
    q=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    b=root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    hs={n:sha(p) for n,p in (("fermionic_homotopy",f),("Euler",e),("six_FB_and_BF",q),("bosonic_homotopy",b))}
    assert hs==signature["inputs_sha256"]
    assert hs["Euler"]==exterior["source_sha256"]["Euler"]
    jo,_=header(f,b"FERMEUH1","<6I2Q")
    eo,_=header(e,b"EQSUSYP1","<6IQ4i")
    qo,_=header(q,b"QGAUGEP1","<4IQ")
    bo,_=header(b,b"BOSGAUH1","<4IQ")
    J=np.memmap(f,dtype="<i2",mode="r",offset=jo+2*D*F*F,shape=(len(PAIRS),F,F))
    H=np.memmap(f,dtype="<i4",mode="r",offset=jo+2*(D+len(PAIRS))*F*F,shape=(len(PAIRS),S,F))
    E=np.memmap(e,dtype="<i2",mode="r",offset=eo+2*66*(B+1)**2,shape=(D,F,F))
    BB=np.memmap(q,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    FF=np.memmap(q,dtype="<i4",mode="r",offset=qo+BB.nbytes,shape=(D,S,F,B))
    kap=np.memmap(b,dtype="<i4",mode="r",offset=bo+8*len(PAIRS)*66*B,shape=(D,len(PAIRS)))
    P=np.eye(F,dtype=np.int64)[S:,:]
    P[:S,:S]=-np.eye(S,dtype=np.int64)  # actual psi0=0 at p=e0+e1
    K=E[0,S:,S:].astype(np.int64)+E[1,S:,S:].astype(np.int64)
    assert not (K-K.T).any()
    rows=[]
    for a,c in ((0,0),(0,16),(16,16)):
        k=PAIRS.index((a,c))
        j=J[k].astype(np.int64)
        assert np.array_equal(j,j.T)
        R=0
        for p in (0,1):
            r6=FF[p,a].astype(np.int64)@BB[c].astype(np.int64)
            r6+=FF[p,c].astype(np.int64)@BB[a].astype(np.int64)
            r6-=12*int(kap[p,k])*np.eye(F,dtype=np.int64)
            gauge=np.zeros_like(r6)
            gauge[p*S:(p+1)*S,:]=H[k]
            assert np.array_equal(9*r6,j@E[p].astype(np.int64)+gauge)
            R=R+r6
        r=9*(P@R[:,S:])
        h=P@j@P.T
        assert np.array_equal(r,h@K)
        assert np.array_equal(r.T,K@h)
        rows.append({"pair":[a,c],"normal_coefficients_e0_and_e1_match_field_homotopy":True,
                     "null_field_and_opposite_dual_equation_blocks_match":True,
                     "nonzero_null_field_residual_cells":int(np.count_nonzero(r))})
    assert all(row["nonzero_null_field_residual_cells"]>0 for row in rows)
    assert readout["literal_old_null_offshell_closure_defects"][0]["quotient_rank"]==145
    return rows


def bockstein_control():
    s=Symbol("s")
    # Two free directions with momentum-dependent unit frames. The
    # kernel at s=0 is not a full-ring field torsion module.
    V=Matrix(((1,s),(0,1)))
    K=V.T*diag(1,s)*V
    x=Matrix((0,1))
    assert K.subs(s,0)*x==zeros(2,1)
    y=(K*x/s).applyfunc(lambda z:z.cancel())
    assert y.subs(s,0)==Matrix((1,1))
    assert x.T*y.subs(s,0)==Matrix([[1]])
    assert x.T*K.diff(s).subs(s,0)*x==Matrix([[1]])
    z=Matrix((2,3))
    assert ((K*(x+s*z)/s)-y-K*z).applyfunc(lambda z:z.cancel())==zeros(2,1)
    assert K.det()==s
    return {"equation_torsion_simple_length":1,"normal_crossing":1,
            "connecting_class_independent_of_lift_mod_equation_image":True}


def seal(root,exterior,signature,old,crossing,flat):
    e,n,o,c,f=(json.loads(p.read_bytes()) for p in (exterior,signature,old,crossing,flat))
    assert c["source_sha256"]["flat_even_simple"]==sha(flat)
    assert o["source_sha256"]["old_crossing"]==sha(crossing)
    assert e["old_Euler_kernel_mod_gauge_at_nonzero_null"]==[128,128]
    assert c["square_free_old_physical_normal_factors_each"]==128
    return {
        "schema":"11d-literal-old-equation-complex-binary-homotopy-physical-boundary-v1",
        "source_sha256":{k:sha(p) for k,p in (("exterior",exterior),("action_signature",signature),
                        ("old_null_readout",old),("crossing",crossing),("flat_theorem",flat))},
        "literal_normal_chain_pair_checks":literal_chain(root,e,n,o),
        "ordinary_equation_cokernel_simple_normal_factors_each_parity":128,
        "regular_field_torsion_on_punctured_normal_charts":0,
        "old_normal_crossing_rank_and_solution_readout_each_parity":128,
        "compact_bockstein_control":bockstein_control(),
        "scope":"literal old fields, actual ordinary gauge, old action and observables, strict physical solution action and binary closure only up to equation chain homotopy off shell; not a new off-shell lift or higher BV coherence"
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for field in ("root","exterior","signature","old","crossing","flat","output"):
        p.add_argument(field,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.exterior,a.signature,a.old,a.crossing,a.flat)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
