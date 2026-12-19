#!/usr/bin/env python3
"""Try only a q77 preparation with the unreplenished q79 budget."""
from argparse import ArgumentParser
from pathlib import Path
from time import monotonic
import json

import numpy as np

from p05_full32_metric_d9_folded_panel76_q79 import (
    A,N,P,Q,ERRORS,inputs,FIRST,Dual,Budget,graph,build_masks,compress,fold,fixed)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('q79',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    z=A.load(a.q79)
    assert z['only_missing_natural_row_in_four_panel']==77
    limit=z['remaining_original_cap']
    assert limit==Q.CAP-z['charged']>0
    st=monotonic()
    base,_,_,_=fixed()
    W=np.column_stack((-np.asarray(base['old_row_elimination'],dtype=np.int64),np.eye(4,dtype=np.int64)))%P
    w=W[1]
    use=np.flatnonzero(w)
    assert len(use)==35
    words,_=inputs()
    ww=[words[42+j] for j in use]
    e=Dual(ww,w[None,use],lambda _:None,check_left=False)
    f,lo,hi,n=e.reader.high(*FIRST[:2])
    out=dict(schema='p05-q77-existing-budget-feasibility-v1',q79=N.W.digest(a.q79),prime=P,
             cap=Q.CAP,already_charged=z['charged'],remaining=limit,plain_q77_support=len(use),
             no_new_descendant_or_amplitude_run=True,prior_A_B_q79_controls_untouched=True)
    try:
        t=Q.packets(f,True,ww)+Q.packets(f,False,ww)
        pp=fold(t,w[use],0)
        h=tuple(map(int,FIRST[1]))
        p0,src=compress(pp,h,emit=True,nrows=1,work_cap=limit)
        out['q77_compression_moves']=sum(p0['arithmetic_work'])
        out['q77_folded_packets']=p0['shared_packets_after']
        a0=[(0,j,j,dict(v),dict(e[0]),()) for j,v,e in src]
        # If prep fits, the unchanged original budget is still shared by
        # the mask-only stage; no forward or actual q77 read is launched.
        cc=Budget(z['charged']+out['q77_compression_moves'])
        pl=Q.FactoredPlan(f,h,{q[2] for q in a0})
        rg=graph(pl,a0)
        try:
            _,_,m=build_masks(f,pl,a0,rg,cc,{})
            out['q77_masks']=m
        except ERRORS as ex:
            out['q77_mask_blocker']=repr(ex)
        out.update(charged_after_mask_preflight=cc.used,mask_meter=cc.note())
    except ERRORS as exc:
        out['q77_prep_blocker']=repr(exc)
    out['seconds']=monotonic()-st
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
