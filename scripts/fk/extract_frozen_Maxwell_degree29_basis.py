#!/usr/bin/env python3
"""Recover the exact archived rank-34 basis and top normalization functional."""

import argparse
import json
from pathlib import Path

import numpy as np

from reconstruct_frozen_Maxwell_degree31 import crt,independent,metric_rows,modvec
from reconstruct_frozen_Maxwell_weighted import combine,trim
from transport_frozen_Maxwell_receivers import digest


def run(old,first,R28,upper,out):
    a=old/'third-band-exact-71.json'
    certify=json.loads(a.read_text())
    cap=json.loads((old/'weighted71-capacity-exact.json').read_text())
    m=old/'packet71/packet.json'
    w=old/'weighted-fast/weighted-rows.npz'
    d,_=combine(old/'weighted71CRT',cap,m,w)
    o=json.loads((first/'exact-first-descendant.json').read_text())
    ids,f,g,_,_,_=crt(first/'CRT',first,json.loads((first/'CRT-capacity.json').read_text()))
    hit=[int(np.searchsorted(ids,q)) for q in o['descendant_selected_rows']]
    assert all(ids[k]==q for k,q in zip(hit,o['descendant_selected_rows'],strict=True))
    allmet=list(metric_rows(R28,upper))
    rows,_=independent(map(modvec,allmet),9)
    assert len(rows)==9
    first=[list(zip(f[k],g[k])) for k in hit]+[allmet[k] for k in rows]
    M=np.array(first,dtype=object)
    part=[(M[...,0],M[...,1])]
    for key in ('D29','E29','Metric26','Metric24'):
        u,v,_=trim(*d[key])
        part.append((u,v))
    x,y=(np.concatenate([v[k] for v in part]) for k in (0,1))
    sel=certify['pivot_rows']
    basis=[[[str(v),str(i)] for v,i in zip(x[j],y[j],strict=True)] for j in sel]
    normal=[(str(v),str(i)) for v,i in zip(d['A3'][0][0],d['A3'][1][0],strict=True)]
    text=dict(schema='11d-frozen-Maxwell-exact-degree29-row-basis-v1',
        source_exact_third_band=digest(a),basis=basis,top_normalization=normal,
        right_hand_side=[str(-2*cap['denominator']['A3']),'0'])
    out.write_text(json.dumps(text,indent=2,sort_keys=True)+'\n')
    print('recovered',len(basis),'exact rows',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('old','first','R28','upper','out'):
        p.add_argument(k,type=Path)
    v=p.parse_args()
    run(v.old,v.first,v.R28,v.upper,v.out)
