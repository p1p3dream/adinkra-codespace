#!/usr/bin/env python3
"""Exact archive and sign controls for the constant-raw-return boost obstruction."""
from argparse import ArgumentParser
from itertools import combinations, combinations_with_replacement
import json
from pathlib import Path

import numpy as np
from sympy import Matrix

from seal_component_euler_action_signature import B,D,F,PAIRS,S,header,sha


def toy():
    eye=np.eye(2,dtype=np.int64)
    z=np.zeros((2,2),dtype=np.int64)
    T=np.array([[0,-1],[1,0]],dtype=np.int64)
    assert np.array_equal(T@T,-eye)
    B0,F0=(eye,-T),(eye,T)
    # Fixed raw B_b and moving rank-one even gauge graph
    # g(s)=(-2s e_1, 1) give the quotient derivative diag(2,0).
    tail=np.array([[1,0]],dtype=np.int64)
    chart=np.array([[2],[0]],dtype=np.int64)
    B1=(z,chart@tail)
    F1=(z,np.diag([0,2]))
    change=np.array([[0,1],[1,0]])
    for a in (0,1):
        for b in (0,1):
            even=B1[a]@F0[b]+B0[a]@F1[b]+B1[b]@F0[a]+B0[b]@F1[a]
            odd=F1[a]@B0[b]+F0[a]@B1[b]+F1[b]@B0[a]+F0[b]@B1[a]
            assert np.array_equal(even,2*change[a,b]*eye)
            assert np.array_equal(odd,2*change[a,b]*eye)
    a,b=0,1
    test=B1[a]@F0[b]+B1[b]@F0[a]+T@B1[a]@F0[a]-T@B1[b]@F0[b]
    assert np.array_equal(test,2*eye)
    wrong=B1[a]@F0[b]+B1[b]@F0[a]+T@B1[a]@F0[a]+T@B1[b]@F0[b]
    mutation=int(np.count_nonzero(wrong-2*eye))
    assert mutation
    return {"timelike_quotient":2,"even_gauge_rank":1,"bound_saturated":True,
            "wrong_cross_sign_nonzero_cells":mutation}


def raised_tail_control(root,input_hash):
    q=root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    assert sha(q)==input_hash
    qo,_=header(q,b"QGAUGEP1","<4IQ")
    raw_b=np.memmap(q,dtype="<i4",mode="r",offset=qo,shape=(S,B,F))[0].astype(np.int64)
    raw_f=np.memmap(q,dtype="<i4",mode="r",offset=qo+4*S*B*F,shape=(D,S,F,B))[0,0].astype(np.int64)
    fields=list(combinations_with_replacement(range(D),2))+list(combinations(range(D),3))
    bi=[i for i,w in enumerate(fields) if 0 not in w]
    tail=[i for i,w in enumerate(fields) if 0 in w]
    bq=raw_b[bi,S:]
    fq6=raw_f[S:,:][:,bi]
    cb=raw_b[tail,S:]
    db=raw_b[tail,:S]
    test=63-S
    psi=(6*np.eye(F-S,dtype=np.int64)-fq6@bq)[:,test]
    assert not (bq@psi).any()
    z=cb@psi
    j=tail.index(fields.index((0,2)))
    assert z[j]==-1
    # This particular diagonal tail vector is cancelable if new degree-zero
    # odd gauge-tail maps are allowed. Do not claim a no-go for those maps.
    solution,params=Matrix(db.tolist()).gauss_jordan_solve(Matrix(z.tolist()))
    solution=solution.subs({p:0 for p in params})
    assert Matrix(db.tolist())*solution==Matrix(z.tolist())
    return {
        "charge":0,"source_coordinate_for_kernel_projector":63,
        "kernel_vector_unnormalized_full_old_F_coordinates":[[int(i+S),int(psi[i])]
                                                             for i in np.flatnonzero(psi)],
        "odd_gauge_counterterm_would_be_needed":True,
        "tail_is_in_image_of_old_gauge_to_gauge_B":True,
        "old_metric_tail":[0,2],"unchanged_tail_diagonal_anticommutator":2*int(z[j]),
    }


def seal(root,witt,w65):
    w=json.loads(witt.read_bytes())
    l=json.loads(w65.read_bytes())
    assert l["input_sha256"]["witt"]==sha(witt)
    b=root/"results/component_boson_closure_gauge_homotopy_v1/device.json.bin"
    assert sha(b)==w["source_sha256"]["bosonic_homotopy"]
    layout=json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    gp=root/layout["formats"]["H1760MJ1"]["path"]
    assert sha(gp)==l["input_sha256"]["gamma"]==layout["formats"]["H1760MJ1"]["sha256"]
    gamma=np.frombuffer(gp.read_bytes(),dtype="i1",offset=8+2*1024*8,count=(D+1)*S*S)
    gamma=gamma.reshape(D+1,S,S).astype(np.int64)
    bo,_=header(b,b"BOSGAUH1","<4IQ")
    t=np.memmap(b,dtype="<i4",mode="r",offset=bo+8*len(PAIRS)*66*B,shape=(D,len(PAIRS)))
    index={ab:k for k,ab in enumerate(PAIRS)}
    ia,ib=np.array(PAIRS).T
    assert np.array_equal((gamma[-1]@gamma[:D])[:,ia,ib],t)
    assert np.array_equal(t[0],[int(a==b) for a,b in PAIRS])
    axes=[]
    for r in range(1,D):
        # Prefer a nonzero off-diagonal spatial charge derivative; the
        # first spatial direction is diagonal in this particular chart.
        offer=[(a,b,int(t[r,index[a,b]])) for a,b in PAIRS if a<b]
        a,b,off=next(((a,b,c) for a,b,c in offer if c),
                    next((p for p in offer if t[r,index[p[1],p[1]]]!=t[r,index[p[0],p[0]]]),None))
        diff=int(t[r,index[b,b]])-int(t[r,index[a,a]])
        normal=4*off*off+diff*diff
        assert normal>0
        axes.append({"spatial_axis":r,"charge_pair":[a,b],"off_diagonal_half_translation":off,
                     "kappa_bb_minus_aa":diff,"invertibility_factor":normal})
    assert axes[1]["charge_pair"]==[0,31] and axes[1]["off_diagonal_half_translation"]==-1
    n,m=l["generic_line_even_odd"]
    assert n==m==32768*65
    g=int(w["old_bosonic_quotient"]["gauge_dimension"])
    assert g==56 and n>2*g
    return {
        "schema":"11d-fixed-raw-B-boost-rank-obstruction-v1",
        "source_sha256":{"W65_line":sha(w65),"witt":sha(witt),
                         "bosonic_homotopy":w["source_sha256"]["bosonic_homotopy"],
                         "BF_FB6":w["source_sha256"]["six_FB_and_BF"],
                         "gamma":l["input_sha256"]["gamma"]},
        "archived_half_translation_cells_checked":int(t.size),
        "boost_axis_nonzero_charge_controls":axes,
        "timelike_free_quotient_even_odd":[n,m],"old_only_even_gauge_rank":g,
        "minimum_even_gauge_graph_rank_for_constant_raw_B":n//2,
        "maximum_rank_from_old_gauge_in_cross_identity":2*g,
        "minimum_sum_projected_raw_B_derivative_ranks_with_old_only_gauge":n//2-g,
        "small_exact_first_jet_control":toy(),
        "literal_raised_auxiliary_even_line_tail_failure":raised_tail_control(
            root,w["source_sha256"]["six_FB_and_BF"]),
        "scope":"constant raw B on a fixed field/charge frame with smooth gauge quotient; no no-go for variable B or enlarged gauge",
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for name in ("root","witt","w65","output"):
        p.add_argument(name,type=Path)
    a=p.parse_args()
    z=seal(a.root,a.witt,a.w65)
    with a.output.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(z["boost_axis_nonzero_charge_controls"][:2],
          z["minimum_even_gauge_graph_rank_for_constant_raw_B"], z["small_exact_first_jet_control"],
          flush=True)
