#!/usr/bin/env python3
"""Literal row layout for the second Maxwell source packet."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np

from run_frozen_Maxwell_complete_packet import J,sha
from seal_frozen_Maxwell_B5_frame import dump


def run(fixture,weights,selector,metric_target,prior,out):
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    from stage_frozen_Maxwell_weighted_rows import halves,stage_coords,sumw
    from stage_frozen_Maxwell_weighted_packet import arrow_buckets,buckets,rectang
    W=np.load(weights)
    S=np.load(prior/'stage.npz')
    B=S['B']
    assert not np.any(B[...,0])
    B=B[...,1]
    C=J(selector/'metric-selector-bank.json')
    F=selector/'metric-selector-bank.npz'
    assert C['operand_sha256']==sha(F)
    R=J(metric_target/'target-selector-routes.json')
    H=metric_target/'target-selector-routes.npz'
    assert R['hashes']['routes']==sha(H)
    m=np.load(H)['metric_coords']
    sw,vw,_,_,_,_,_=action_basis(J(fixture))
    f3=tuple(combinations(range(11),3))
    h=halves(sw,16)
    A=[];Psi=[]; stats={}
    for r in range(32,11,-2):
        a=stage_coords(h,[sumw(vw,q) for q in f3],r,(36-r)//2)
        A.append(a)
        use=np.asarray([8 not in q for q in f3])
        stats[f'A{r}']=[len(a),int(use[a[:,1]].sum())]
    for r in range(31,10,-2):
        weights_psi=[tuple(a+b for a,b in zip(v,s,strict=True)) for v in vw for s in sw]
        z=stage_coords(h,weights_psi,r,(37-r)//2)
        # Quotient by p epsilon, the vector component v_4^-.
        z=z[z[:,1]//32!=8]
        Psi.append(z)
        stats[f'psi_quotient_{r}']=len(z)
    a=np.concatenate(A);z=np.concatenate(Psi)
    cut=np.asarray([8 not in q for q in f3])[a[:,1]]
    gz=buckets(z); words=sorted(gz)
    L,Lv=rectang(arrow_buckets(a,words,B),3)
    j,jv=rectang([gz[w] for w in words],2)
    ga=buckets(a)
    aw,av=rectang(list(ga.values()),2)
    assert len(m)==R['metric_coordinates']
    out.mkdir(parents=True,exist_ok=True)
    f=out/'metric-packet-layout.npz'
    np.savez_compressed(f,A3_rows=a,A3_quotient_rows=np.flatnonzero(cut),A3_words=np.array(list(ga),dtype=np.uint32),
         A3_by_word=aw,A3_by_word_valid=av,psi_rows=z,psi_row_count=len(z),psi_by_word=j,psi_by_word_valid=jv,
         DA_inputs=L,DA_inputs_valid=Lv,metric_coords=m,bracket=B,psi540=np.load(F)['psi540'])
    receipt=dict(schema='11d-frozen-Maxwell-metric-source-literal-output-layout-v1',
         source_momentum_packet_weights={'H':33,'scale':34},A3_rows=len(a),A3_quotient=int(cut.sum()),
         psi_quotient=len(z),metric_quotient=len(m),DA_routes=int(Lv.sum()),by_grade=stats,
         constraint='Zero A3 and psi in their gradient quotients, and match the selected metric target.',
         artifact_sha256=sha(f),input_sha256=dict(fixture=sha(fixture),weights=sha(weights),
                       selector=sha(F),target_layout=sha(H)),ranks_not_yet_computed=True)
    dump(out/'metric-packet-layout.json',receipt)
    print(receipt,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('fixture','weights','selector','metric_target','prior','out'):p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
