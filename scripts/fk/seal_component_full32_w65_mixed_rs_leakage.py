#!/usr/bin/env python3
"""Exact old A3 Gram and mixed metric/A3 RS leakage of the sealed W65 embedding."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import B,D,F,S,header,sha


def seal(root,w65,metric):
    z=json.loads(w65.read_bytes())
    m=json.loads(metric.read_bytes())
    assert m["input_sha256"]["W65_shared"]==sha(w65)
    assert m["forward_metric_charge_image_projector_scalar"]==6
    assert z["cross_Hom_multiplicities"]==[[0,0,0,1],[0,1,1,0],[0,0,1,0],[1,0,0,1]]
    q=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    assert sha(q)==m["input_sha256"]["archived_FB6"]
    files=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    gp=root/files["formats"]["H1760MJ1"]["path"]
    assert sha(gp)==m["input_sha256"]["gamma"]
    gamma=np.frombuffer(gp.read_bytes(),dtype="i1",offset=8+2*S*S*8,count=D*S*S)
    Y=gamma.reshape(D,S,S)[1:].reshape(F-S,S).astype(np.int64)
    I=np.eye(F-S,dtype=np.int64)
    assert np.array_equal(Y.T@Y,10*np.eye(S,dtype=np.int64))
    Pi10=10*I-Y@Y.T
    qo,_=header(q,b"QGAUGEP1","<4IQ")
    bf=np.memmap(q,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))
    fb=np.memmap(q,dtype="<i4",mode="r",offset=qo+bf.nbytes,shape=(D,S,F,B))
    seq=list(combinations(range(D),3))
    A=[66+i for i,ws in enumerate(seq) if 0 not in ws]
    assert len(A)==120
    rs=np.zeros((F-S,F-S),dtype=np.int64)
    tr=np.zeros((S,S),dtype=np.int64)
    mix=np.zeros((F-S,S),dtype=np.int64)
    for a in range(S):
        Z=fb[0,a,S:,:][:,A].astype(np.int64)
        rr=Pi10@Z
        ss=Y.T@Z
        rs+=rr@rr.T
        tr+=ss@ss.T
        mix+=rr@ss.T
    assert np.array_equal(rs,2520*Pi10)
    assert np.array_equal(tr,120*np.eye(S,dtype=np.int64))
    assert not mix.any()
    # Undo inverse A3 metric 2, and FB6 scale6; the projector numerators carry 10.
    c_A=Fraction(2*2520*10,36*100)
    c_trace=Fraction(120,20)
    assert c_A==14 and c_trace==6
    mc,ad,ae=map(Fraction,z["squared_unit_positive_rows_metric_overlap_separate"])
    tm,td,te=map(Fraction,z["physical_normalized_RS_target_magnitudes_squared_metric_120create_120annihilate"])
    assert (tm,td,te)==(2,2,2)
    assert mc/(tm/6)==1
    d2,e2=ad/(td/c_A),ae/(te/c_A)
    assert (d2,e2)==(Fraction(7,3),Fraction(10,3))
    # Use A3 channel rescaled by sqrt(3/7), after fixing the phase by the old paired arrow.
    # W65 ambient T_B block is [[1,1],[1,1+e2/d2]]; old forward block is all 6.
    G=[[Fraction(-5),Fraction(-5)],[Fraction(-5),1+e2/d2-6]]
    determinant=G[0][0]*G[1][1]-G[0][1]*G[1][0]
    assert determinant==Fraction(-50,7)
    return {"schema":"11d-W65-metric-A3-mixed-RS-signed-leakage-v1",
            "source_sha256":{"W65":sha(w65),"metric_leakage":sha(metric)},
            "literal_threeform_RS_Gram_cells":int(rs.size),
            "literal_threeform_trace_Gram_cells":int(tr.size),
            "literal_threeform_mixed_Gram_zero_cells":int(mix.size),
            "normalized_old_threeform_RS_Gram_scalar":int(c_A),
            "normalized_absolute_old_threeform_trace_Gram_scalar":int(c_trace),
            "ambient_same_RS_row_threeform_amplitude_squared":str(d2),
            "ambient_separate_RS_row_threeform_amplitude_squared":str(e2),
            "rescaled_collective_RS_leakage_matrix":[[str(a) for a in row] for row in G],
            "rescaled_collective_RS_leakage_determinant":str(determinant),
            "combined_RS_leakage_real_inertia":[288,288,0],
            "metric_plus_threeform_RS_real_inertia":[1728,288,0],
            "old_scalar_and_threeform_trace_leakage_kernel_dimension":64,
            "scope":"metric and three-form collective old RS isotypic; trace cancellation algebraic; other three-form channels not classified"}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","w65","metric","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.w65,a.metric)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z)
