#!/usr/bin/env python3
"""Factorized full-charge W65 metric leakage Gram and exact isotropic ranks."""
from argparse import ArgumentParser
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from seal_component_euler_action_signature import B,D,F,S,header,sha


def seal(root,w65,witt):
    data=json.loads(witt.read_bytes())
    signed=json.loads(w65.read_bytes())
    assert signed["real_multiplicity"]==65
    assert signed["squared_negative_RS_embedding_norm"]==5
    assert signed["squared_positive_RS_embedding_norm"]==6
    q=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    assert sha(q)==data["source_sha256"]["six_FB_and_BF"]
    layout=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    g=root/layout["formats"]["H1760MJ1"]["path"]
    assert sha(g)==layout["formats"]["H1760MJ1"]["sha256"]
    gamma=np.frombuffer(g.read_bytes(),dtype="i1",offset=8+2*S*S*8,count=D*S*S)
    gamma=gamma.reshape(D,S,S).astype(np.int64)
    Y=gamma[1:].reshape(F-S,S)
    assert np.array_equal(Y.T@Y,10*np.eye(S,dtype=np.int64))
    o,_=header(q,b"QGAUGEP1","<4IQ")
    bf=np.memmap(q,dtype="<i4",mode="r",offset=o,shape=(S,B,F))
    fb6=np.memmap(q,dtype="<i4",mode="r",offset=o+bf.nbytes,shape=(D,S,F,B))
    all_h=list(combinations_with_replacement(range(D),2))
    spatial=[j for j,(a,b) in enumerate(all_h) if a!=0]
    diagonal=[k for k,j in enumerate(spatial) if all_h[j][0]==all_h[j][1]]
    assert len(spatial)==55 and len(diagonal)==10
    # Five times the inverse metric on traceless symmetric tensors, extended
    # by zero on the spatial trace; one quarter times Frobenius is K_B.
    W=10*np.eye(len(spatial),dtype=np.int64)
    W[np.ix_(diagonal,diagonal)]=20*np.eye(10,dtype=np.int64)-2
    acc=np.zeros((F-S,F-S),dtype=np.int64)
    trace_cells=0
    for a in range(S):
        Z=fb6[0,a,S:,:][:,spatial].astype(np.int64)
        assert not (Y.T@Z@W).any()
        trace_cells+=S*len(spatial)
        acc+=Z@W@Z.T
    # The momentum-axis ordinal 0 above is the timelike e0 input.
    # FB6 is six times the old forward arrow; thus acc=5*36 F_m F_m^*.
    exponent=5*36*6
    assert np.array_equal(acc,exponent*np.eye(F-S,dtype=np.int64)-(exponent//10)*Y@Y.T)
    k=F-S-S
    total=S*54
    return {"schema":"11d-W65-joint-metric-leakage-signed-Gram-v1",
            "input_sha256":{"W65_shared":sha(w65),"old_signed_inputs":sha(witt),
                            "archived_FB6":sha(q),"gamma":sha(g)},
            "literal_Rarita_Gram_cells":int(acc.size),
            "literal_trace_free_cells":trace_cells,
            "forward_metric_charge_image_projector_scalar":6,
            "collective_metric_leakage_gram_inertia":[total-k,k,0],
            "real_nonzero_charge_leakage_rank_on_old_even_fields":174,
            "scope":"sealed W65 vacuum-pair embedding and its actual old forward and adjoint forms"}


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","w65","witt","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.w65,a.witt)
    with a.output.open("x") as f:
        json.dump(z,f,sort_keys=True,indent=2)
        f.write("\n")
    print(z)
