#!/usr/bin/env python3
"""Direct unassembled raw descendant controls on third-band PBW word slices."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch

from run_frozen_Maxwell_degree31_gpu import Device, sh


def run(prior,stage,weights,record,out,degree=29,probe=None):
    meta=json.loads((record/'device.json').read_text())
    p,i=meta['prime'],meta['i_residue']
    assert meta['residue_sha256']==sh(record/'rows.npz')
    W=np.load(weights)
    b=np.load(stage/'weighted-packet.npz')
    x=np.load(record/'rows.npz')
    packet=np.load(prior/'stage.npz')
    D=Device(p,i)
    F=x['A3'].shape[1]
    tag='DA_inputs' if degree==29 else f'DA{degree}_inputs'
    dn,rn=f'D{degree}',f'E{degree}'
    links=b[tag]
    live=np.flatnonzero(np.any(b[tag+'_valid'],axis=1))
    sample=live[np.linspace(0,len(live)-1,17,dtype=int)]
    assert len(np.unique(sample))==17
    explicit=[]
    if probe is not None:
        explicit=json.loads(probe.read_text())['probes'][dn]
        numbers=b[dn+'_by_word'][...,1]
        mask=b[dn+'_by_word_valid']
        add=np.flatnonzero(np.any(np.isin(numbers,explicit)&mask,axis=1))
        sample=np.union1d(sample,add)
    shape=(len(sample),165*32,F)
    c=np.zeros(shape,dtype=np.int64)
    for j,k in enumerate(sample):
        for op,s,f in links[k]:
            if f:
                z=pow(4096*i,abs(int(f))-1,p)*(1 if f>0 else -1)
                c[j,op]+=z*x['A3'][s].astype(np.int64)
    vc=D.g(W['V3'],int(W['V3_div']))
    si=D.g(W['SI'],int(W['SI_div']))
    y=D.center(D.dot(vc.expand(len(c),-1,-1),D.center(D.data(c)).reshape(len(c),165,-1),
                     165*D.m**2,batch=True))
    y=y.reshape(len(c),165,32,F).permute(0,1,3,2).reshape(-1,32)
    y=D.center(D.dot(y,si,32*D.m**2)).reshape(len(c),165,F,32)
    y=y.permute(1,3,0,2).reshape(165*32,len(c)*F).contiguous()

    prim=np.load(prior/'raw-DA3-primitive-curl.npz')
    cols=np.repeat(np.arange(5280),np.diff(prim['offsets'].astype(np.int64)))
    r=prim['rows'].astype(np.int64)
    s=np.argsort(r,kind='stable')
    coeff=(prim['real'].astype(np.int64)+i*prim['imag'].astype(np.int64))%p
    coeff=((coeff+D.m)%p-D.m).astype(np.float32)
    lens=np.bincount(r,minlength=10560)
    assert int(lens.max())*D.m**2<2**24
    L=torch.sparse_csr_tensor(D.data(np.r_[0,np.cumsum(lens)]),D.data(cols[s]),
                              D.data(coeff[s]),size=(10560,5280),device='cuda')
    z=D.center(torch.sparse.mm(L,y.float()))
    E=np.load(prior/'Euler-banks.npz')
    V=D.g(E['Rarita'])
    e=torch.zeros((352,y.shape[1]),device='cuda',dtype=torch.float32)
    for l in range(0,5280,512):
        e=D.center(e+D.center(D.dot(V[:,l:l+512],y[l:l+512],512*D.m**2)))

    def check(o,rank,names,geo):
        Wf=D.g(W[geo],int(W[geo+'_div']))
        t=D.center(D.dot(si.expand(rank,-1,-1),o.reshape(rank,32,-1),
                         32*D.m**2,batch=True))
        t=D.center(D.dot(Wf,t.reshape(rank,-1),rank*D.m**2))
        t=t.reshape(rank*32,len(sample),F).permute(1,0,2).to(torch.int16).cpu().numpy()
        expected=np.zeros(t.shape,dtype=np.int16)
        for j,k in enumerate(sample):
            for f,jj in b[names+'_by_word'][k,b[names+'_by_word_valid'][k]]:
                expected[j,f]=x[names][jj]
        assert np.array_equal((t-expected)%p,np.zeros_like(t)), names
        return t.size
    d=check(z,330,dn,'V4I')
    e=check(e,11,rn,'VI')
    out.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-weighted-third-independent-device-control-v1',
        input_device_sha256=sh(record/'device.json'),weighted_sha256=sh(weights),prime=p,i=i,
        selected_distinct_word_slices=len(sample),independent_all_descendant_cells=d,
        degree=degree,explicit_obstruction_probe_rows=explicit,
        independent_all_Rarita_Euler_cells=e,all_omitted_output_cells_in_the_slices_are_zero=True),
        indent=2,sort_keys=True)+'\n')
    print(len(sample),d,e,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('prior','stage','weights','record','out'):
        p.add_argument(a,type=Path)
    p.add_argument('--degree',type=int,default=29)
    p.add_argument('--probe',type=Path)
    z=p.parse_args()
    run(z.prior,z.stage,z.weights,z.record,z.out,z.degree,z.probe)
