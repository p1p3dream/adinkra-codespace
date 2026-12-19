#!/usr/bin/env python3
"""GPU coefficient replay of a literal H21 to D25 covector."""
import argparse
import json
from pathlib import Path

import numpy as np
import torch

from run_frozen_Maxwell_degree31_gpu import Device,sh
from run_frozen_Maxwell_weighted_gpu import cartan_operator


def run(prior,bank,weights,stage,out):
    S=np.load(stage/'H21-D25-sparse-routes.npz')
    stage_meta=json.loads((stage/'H21-D25-sparse-routes.json').read_text())
    assert stage_meta['stages']==dict(routed_inputs=sh(stage/'H21-D25-sparse-routes.npz'),weights=sh(weights))
    W=np.load(weights)
    R=np.load(prior/'raw-DA3-primitive-curl.npz')
    src=np.repeat(np.arange(5280),np.diff(R['offsets'].astype(np.int64)))
    op=int(S['output_field'])
    cases=[]
    for P,i in ((257,16),(257,241),(241,64)):
        d=Device(P,i)
        d.mark('initial')
        C,_=d.matrix(prior,np.load(prior/'stage.npz'),bank)
        A=d.data(S['edges'].astype(np.int64))
        packed_forms=np.unique(S['edges'][:,1])
        ds=np.zeros(165,dtype=np.int64);ds[packed_forms]=np.arange(len(packed_forms))
        fv=d.g(W['V3I'][packed_forms],int(W['V3I_div']))
        ind,back=np.unique(S['edges'][:,0],return_inverse=True)
        y=d.center(d.dot(fv,C[:,d.data(ind)],165*d.m**2)).int()
        y=y[d.data(ds[S['edges'][:,1]]),d.data(back)]
        del C
        base=np.zeros((10560,5280),dtype=np.int16)
        base[R['rows'],src]=((R['real']+i*R['imag']+d.m)%P-d.m).astype(np.int16)
        M=cartan_operator(d,d.data(base),4,W)
        y=d.center(y*M[op,A[:,2]].int()*A[:,4])
        z=torch.zeros(len(S['keys']),device='cuda',dtype=torch.int32)
        z.index_add_(0,A[:,3],y.int())
        result=(d.center(z).cpu().numpy()%P).tolist()
        cases.append(dict(prime=P,i_residue=i,nonzero=sum(v!=0 for v in result),coefficients=result))
        d.mark('literal_H21_D25_covector')
    out.write_text(json.dumps(dict(schema='11d-frozen-H21-D25-CUDA-covectors-v1',
        stage_sha256=sh(stage/'H21-D25-sparse-routes.npz'),cases=cases),indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('prior','bank','weights','stage','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    run(a.prior,a.bank,a.weights,a.stage,a.out)
