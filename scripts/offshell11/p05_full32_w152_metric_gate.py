#!/usr/bin/env python3
"""Exact paired ordinary metric channels for the one-120 and negative spinor pair."""
from argparse import ArgumentParser
from collections import defaultdict, deque
from fractions import Fraction as Q
import json
from pathlib import Path

from p05_full32_rest_forward import sha
from p05_full32_rest_forward_symbol import S,W,N,wt,add,act,combine,null,raised,keep,spin,clean


def normalized_creation():
    weights=[add(wt(i),wt(j)) for i,j in W]
    h=(4,0,0,0,0)
    target=(3,1,1,1,-1)
    units=[{(i,j):1} for i in range(N) for j in range(N) if add(weights[i],weights[j],-1)==h]
    ns=null([raised(m) for m in units])
    assert len(ns)==1
    H=combine(units,ns[0])
    X=defaultdict(list)
    X[h]=[H]
    queue=deque([(h,H)])
    roots=[tuple(2*(int(j==r)-int(j==r+1)) for j in range(5))
           for r in range(4)]+[(0,0,0,2,2)]
    while queue:
        weight,v=queue.popleft()
        for r in range(5):
            lo=add(weight,roots[r],-1)
            w=act(v,r,True)
            if w and keep(X[lo],w):
                X[lo].append(w)
                queue.append((lo,w))
    assert sum(map(len,X.values()))==54
    panel=[(i,v) for i in S for v in X[add(target,wt(i),-1)]]
    def upper(i,v):
        d=defaultdict(int)
        for r in range(5):
            for j,c in spin(i,r,False):
                for k,a in v.items():
                    d[r,j,k]+=a*c
            for k,a in act(v,r,False).items():
                d[r,i,k]+=a
        return clean(d)
    ns=null([upper(i,v) for i,v in panel])
    assert len(panel)==5 and len(ns)==1
    source=combine([{
        (i,j,k):a for (j,k),a in m.items()
    } for i,m in panel],ns[0])
    image=defaultdict(int)
    for (i,j,k),value in source.items():
        a,b=W[j]
        if i==a or i==b:
            continue
        word=tuple(sorted((i,a,b)))
        image[word,k]+=(-1)**(int(i>a)+int(i>b))*value
    image=clean(image)
    assert len(image)==200 and image[min(image)]==-1
    inp=sum(Q(v)**2 for v in source.values())
    out=sum(Q(v)**2 for v in image.values())
    return inp,out,out/inp


def build(root):
    p05=root/"docs/11d-offshell-work/P05"
    files={k:p05/v for k,v in {
        "character":"p05_full32_rest_character-20261202.json",
        "selector":"p05_full32_scalar_one120_selector-20261203.json",
        "old_reverse":"p05_full32_rest_reverse-20261202.json",
        "prior_symbol":"p05_full32_rest_forward_symbol-20261202.json",
    }.items()}
    digests={k:sha(v) for k,v in files.items()}
    char,selector,reverse,prior=[json.loads(v.read_text()) for v in files.values()]
    assert selector["input_sha256"]["character"]==digests["character"]
    assert prior["wedge_image_nonzero_cells"]==200
    pos=[r["multiplicities"] for r in char["irreducible_twists_through_400"] if r["dim"]==120]
    assert pos==[[2,4,7,2,5,2,5]]
    neg=[sum(x) for x in zip(*(char["twisted_multiplicities"][k] for k in ("16+","16-")))]
    assert neg==[2,0,4,4,3,4,3]
    assert char["twist120_exterior_levels"]["gamma_traceless_vector_spinor_-1"]["3"]==2
    trace_norm=10*Q(reverse["ordinary_rest_pairing_weights"]["metric_trace"])
    trace_target=Q(1,2)**2*10*Q(reverse["ordinary_rest_pairing_weights"]["embedded_spinor_trace"])
    assert trace_norm==trace_target==-Q(45,2)
    S0,S1,rho=normalized_creation()
    assert rho>0 and rho<=3
    # Real source pair halves the degree-2 norm while normalized polar
    # charge contributes sqrt(2); hence rho is the true squared reduced
    # coefficient for the chosen degree-3 readout.
    z2=6/rho
    n2=z2-1
    assert z2>1
    return {
        "schema":"p05-full32-w152-ordinary-metric-paired-gate-v1",
        "scope":"W152 at normalized timelike momentum: trace and traceless metric channels and their signed adjoints only. No three-form arrows, arbitrary stationary elimination, or Lorentz/null lift.",
        "input_sha256":digests,
        "old_type_order":["trace","metric_54","three_form","16_minus","144_minus","16_plus","144_plus"],
        "positive_and_negative_multiplicities":[pos[0],neg],
        "metric_trace_and_charge_image_signed_norm_squared_h_equals_I":str(trace_norm),
        "highest_gamma_channel_source_squared_norm":str(S0),
        "highest_gamma_channel_wedge_image_squared_norm":str(S1),
        "positive_metric_support_degrees":[2,14],
        "positive_gamma_readout_degrees_for_two_chiralities":[3,13],
        "normalized_creation_squared":str(rho),
        "ordinary_reduced_metric_target_squared":"6",
        "positive_gamma_embedding_squared_norm_of_construction":str(z2),
        "negative_gamma_embedding_squared_norm_of_construction":str(n2),
        "paired_metric_channels_pass":True,
    }


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,default=Path(__file__).resolve().parents[2])
    print(json.dumps(build(p.parse_args().root),indent=2,sort_keys=True))
