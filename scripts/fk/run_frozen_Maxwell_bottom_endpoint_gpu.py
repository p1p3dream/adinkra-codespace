#!/usr/bin/env python3
"""Check the literal H19 to A16 endpoint on the CUDA source compiler."""

import argparse
import json
from pathlib import Path

import numpy as np
import torch

from run_frozen_Maxwell_degree31_gpu import Device,sh
from run_frozen_Maxwell_weighted_gpu import phase_table


def run(prior,bank,weights,endpoint,out):
    m=json.loads((endpoint/'endpoint.json').read_text())
    G=np.load(weights)
    src=np.fromfile(endpoint/'source-keys.u32',dtype='<u4').reshape(-1,3)
    edges=np.fromfile(endpoint/'A3-routes.bin',dtype='<i4').reshape(-1,3)
    result=[]
    for P,i in ((257,16),(257,241),(241,64)):
        if i*i%P!=P-1:
            i=next(j for j in range(1,1+P//2) if j*j%P==P-1)
        d=Device(P,i);d.mark('initial')
        st=np.load(prior/'stage.npz')
        C,_=d.matrix(prior,st,bank)
        V=d.g(G['V3I'],int(G['V3I_div']))[m['A3_Cartan_form_row']:m['A3_Cartan_form_row']+1]
        E=d.data(edges.astype(np.int64))
        Cart=d.center(d.dot(V,C[:,E[:,0]].contiguous(),165*d.m**2)).reshape(-1).to(torch.int32)
        phase=phase_table(d)[4+E[:,2]]
        M=torch.zeros(len(src),device='cuda',dtype=torch.int32)
        M.index_add_(0,E[:,1],d.center(Cart*phase).int())
        M=d.center(M).cpu().numpy()
        sl=[]
        for k in m['cases']:
            a,b=k['range']
            z=np.flatnonzero(M[a:b])
            sample=None if not len(z) else dict(source_index=int(z[0])+a,
                source_word_and_frame=src[int(z[0])+a].tolist(),residue=int(M[int(z[0])+a])%P)
            sl.append(dict(source_exterior_degree=k['source_exterior_degree'],scalar=k['scalar'],
                normalized_pointwise_rank=int(bool(len(z))),nonzero_source_slots=len(z),
                first_nonzero_minor=sample))
        assert sl[0]['normalized_pointwise_rank']==1
        h0=m['cases'][0]['range']
        a,b=next(q['range'] for q in m['cases']
                 if q['source_exterior_degree']==13 and not q['scalar'])
        result.append(dict(prime=P,i_residue=i,results=sl,
                           H19_literal_endpoint_coefficients=(M[h0[0]:h0[1]]%P).tolist(),
                           H13_literal_endpoint_coefficients=(M[a:b]%P).tolist()))
    out.write_text(json.dumps(dict(schema='11d-frozen-Maxwell-bottom-literal-pointwise-endpoint-GPU-v1',
        input_sha256=dict(weights=sh(weights),stage=sh(prior/'manifest.json'),
                           endpoint=sh(endpoint/'endpoint.json'),routes=sh(endpoint/'A3-routes.bin')),
        pointwise_H19_endpoint_nonzero_characteristic_zero=True,cases=result,
        scope='Nonzero in pointwise source weights only; no globally covariant H19 preimage is certified.'),
        indent=2,sort_keys=True)+'\n')
    print(result[0],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('prior','bank','weights','endpoint','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.prior,a.bank,a.weights,a.endpoint,a.out)
