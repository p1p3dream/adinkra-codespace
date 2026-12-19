#!/usr/bin/env python3
"""Cross-check the Cartan restriction against the unpruned 71-input device run."""

import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
import torch

from run_frozen_Maxwell_degree31_gpu import Device, sh

FULL=(1<<32)-1


def bit(j):
    return (1<<j)


def verify(stage,bank,weights,out,P,I):
    D=Device(P,I)
    gd=np.load(weights)
    s=np.load(stage/'stage.npz')
    C,inv=D.matrix(stage,s,bank)
    A=D.route(s,C)
    d,raw=D.primitive(stage,s,A,inv)
    box=A.permute(1,0,2).reshape(165,-1).contiguous()
    v3=D.g(gd['V3I'],int(gd['V3I_div']))
    Ac=D.center(D.dot(v3,box,165*D.m**2)).reshape(165,len(A),71)
    Ac=Ac.transpose(0,1).contiguous()
    masks=[FULL]+[FULL^bit(i)^bit(j) for i,j in combinations(range(32),2)]
    idx={m:i for i,m in enumerate(masks)}
    support=None

    def clear_test(cube,group,id_from_mask):
        nonlocal support
        shape=cube.shape
        mx=cube.abs().max().item()
        support=0
        selected=torch.zeros(shape[:2],device='cuda',dtype=torch.bool)
        for k in group:
            coords=gd[k]
            ix=np.array([id_from_mask[int(m)] for m,_ in coords],dtype=np.int64)
            j=coords[:,1].astype(np.int64)
            selected[D.data(ix),D.data(j)]=True
        actual=int(torch.count_nonzero(torch.any(cube!=0,dim=-1)).item())
        assert not torch.any(cube[~selected]), (group,actual,selected.sum().item())
        return dict(coords=int(selected.sum().item()),nonzero_coords=actual,left_out_rows=0)

    aa=clear_test(Ac,['A32','A30'],idx)
    SI=D.g(gd['SI'],int(gd['SI_div']))
    V4=D.g(gd['V4I'],int(gd['V4I_div']))
    b=d.reshape(330,32,-1)
    b=D.center(D.dot(SI.expand(330,-1,-1),b,32*D.m**2,batch=True))
    b=D.center(D.dot(V4,b.reshape(330,-1),330*D.m**2))
    b=b.reshape(10560,32,71).transpose(0,1).contiguous()
    dc=clear_test(b,['D31'],{FULL^bit(i):i for i in range(32)})

    # Check all existing degree-31 ordinary Rarita Euler rows too.
    e=np.load(stage/'Euler-banks.npz')
    v1=D.g(gd['VI'],int(gd['VI_div']))
    q=D.g(e['Rarita'])
    B=torch.zeros((352,32*71),device='cuda',dtype=torch.float32)
    for k in range(0,q.shape[1],512):
        B=D.center(B+D.center(D.dot(q[:,k:k+512],raw[k:k+512],512*D.m**2)))
    yc=D.center(D.dot(SI.expand(11,-1,-1),B.reshape(11,32,-1),32*D.m**2,batch=True))
    yc=D.center(D.dot(v1,yc.reshape(11,-1),11*D.m**2))
    yc=yc.reshape(352,32,71).transpose(0,1).contiguous()
    rc=clear_test(yc,['Rarita_E31'],{FULL^bit(i):i for i in range(32)})
    meta=dict(schema='11d-frozen-Maxwell-unpruned-Cartan-support-check-v1',prime=P,residue_i=I,
              weighted_rows_sha256=sh(weights),stage_sha256=sh(stage/'manifest.json'),
              full_A3_and_descendant_source_columns=71,A3=aa,D31=dc,Rarita_E31=rc)
    out.write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n')
    print(meta,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('stage','bank','weights','out'):
        p.add_argument(a,type=Path)
    p.add_argument('--prime',type=int,default=257)
    p.add_argument('--i',type=int,default=16)
    q=p.parse_args()
    verify(q.stage,q.bank,q.weights,q.out,q.prime,q.i)
