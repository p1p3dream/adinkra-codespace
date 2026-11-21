#!/usr/bin/env python3
"""Evaluate the literal metric selector target for the normalized matter witness."""
import argparse
from pathlib import Path

import numpy as np

from frozen_Maxwell_signed_limbs import reduce_signed
from run_frozen_Maxwell_complete_packet import J,sha,P
from seal_frozen_Maxwell_B5_frame import dump


def run(prior,all_weights,source,modular,routes,out):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays,gpu_a,gpu_d
    source_seal=source/'packet.json'; P0=J(source_seal)
    part=J(source/'source-partitions.json')
    assert part['packet_sha256']==sha(source_seal)
    band=J(modular/'sealed-873-mod257.json')
    assert band['bottom']==band['normalization']==1 and band['bottom_is_fixed_by_constraints_and_top']
    assert sha(modular/'sealed-873-mod257.json')==P0['inputs']['modular_witness']
    V=dict(band['normalized_combination']); jj=P0['joint_columns']
    assert set(V)<=set(jj)
    v=np.array([V.get(j,0)*pow(int(d),-1,P)%P for j,d in zip(jj,P0['modular_column_rescalings'],strict=True)],
               dtype=np.int64)
    x=source/'weighted-packet.npz'
    assert sha(x)==P0['hashes'][x.name]
    D=Device(P,16); D.mark('initial')
    # The exact source cartridge is block diagonal. Reduce integers only
    # inside the stored nonzero column groups, then form the one-column witness.
    weights=all_arrays(all_weights)
    raw=all_arrays(x)
    R=raw.pop('signed_limbs')
    y=[]; row=col=0
    for n,k in part['ordered_part_shapes']:
        S=R[row:row+n,col:col+k]
        if not np.any(v[col:col+k]):
            y.append(torch.zeros((n,1),dtype=torch.float16,device='cuda'))
        else:
            A=reduce_signed({'signed_limbs':S},P)
            a=D.scalar(D.center(D.data(A))); b=D.scalar(D.center(D.data(v[col:col+k,None])))
            y.append(D.scalar(D.center(D.dot(a,b,k*D.m**2))))
        row+=n;col+=k
    assert [row,col]==part['source_shape']
    del R,S
    X=torch.cat(y)
    del y
    D.mark('normalized_source')
    base=all_arrays(prior/'stage.npz')
    C,_=D.matrix(prior,base,prior)
    V3I=D.g(weights['V3I'],int(weights['V3I_div']))
    for j in range(0,C.shape[1],8192):
        t=C[:,j:j+8192].contiguous()
        C[:,j:j+8192]=D.center(D.dot(V3I,t,165*D.m**2))
    A=gpu_a(D,C,X,raw,source)
    del C,X
    S=J(routes/'target-selector-routes.json')
    f=routes/'target-selector-routes.npz'
    assert S['hashes']['routes']==sha(f) and S['hashes']['weights']==sha(all_weights)
    F=all_arrays(f)
    assert np.array_equal(F['source_words'],raw['A3_rows'])
    assert len(A)==len(F['source_words'])
    assert int(A[0].item())%P==1 and int(A[P0['bottom_index']].item())%P==1
    K=D.g(F['cartan_bank'],int(F['cartan_denominator']))
    Z=gpu_d(D,K,A,F,'precharge')
    t=D.data(F['charge_rows'].astype(np.int64))
    # Contract the second charge. All signed contributions fit int32.
    c=t[:,2]+4096*D.i*t[:,3]
    c=D.center(c).int()
    y0=torch.zeros(len(F['metric_coords']),dtype=torch.int32,device='cuda')
    y0.index_add_(0,t[:,0],c*Z[t[:,1],0].int())
    q=F['charge_square']; phase=(int(q[0])+int(q[1])*D.i)%P
    Y=D.center(-pow(phase,-1,P)*D.center(y0))
    D.mark('metric_target')
    out.mkdir(parents=True,exist_ok=True)
    f=out/'metric-target.mod257.npz'
    np.savez_compressed(f,coordinates=F['metric_coords'],residues=Y.cpu().numpy(),
                        matter_A3= A[:,0].cpu().numpy())
    cases={}
    grade=np.bitwise_count(F['metric_coords'][:,0])
    for n in sorted(set(grade.tolist())):
        q=Y[D.data(np.flatnonzero(grade==n))]
        cases[str(n)]=dict(rows=len(q),nonzero=int(torch.count_nonzero(q).item()))
    dump(out/'metric-target.mod257.json',dict(schema='11d-frozen-Maxwell-fixed-pair-metric-target-mod257-v1',
         prime=P,imag=16,normalized_A3_top=1,normalized_A3_bottom=1,
         matter_source_sha256=sha(source_seal),modular_witness_sha256=P0['inputs']['modular_witness'],
         selector_routes_sha256=S['hashes']['routes'],output_sha256=sha(f),by_grade=cases,
         remaining='Solve the metric source packet for this required target and test all selector and matter-curvature equations.'))
    print('metric target support by grade',cases,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('prior','all_weights','source','modular','routes','out'):p.add_argument(k,type=Path)
    a=vars(p.parse_args());run(**a)
