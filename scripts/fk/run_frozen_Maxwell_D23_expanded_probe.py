#!/usr/bin/env python3
"""Complete two additional exact source columns at the D23 and metric22 cutoffs."""
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path

import numpy as np

from probe_frozen_Maxwell_D23_bridge import sha,J


def stage(results,fixture,source,weights,old_stage,old_kernel,new,out):
    from stage_frozen_Maxwell_weighted_packet import metric_bank
    from stage_frozen_Maxwell_weighted_rows import halves, stage_coords, sumw
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    out.mkdir(parents=True,exist_ok=True)
    W=np.load(weights)
    S=np.load(source/'weighted-packet.npz')
    frames=[]
    values=[]
    for j,g in enumerate((19,21)):
        f=new/f'H{g}.npz'
        assert sha(f)==J(new/f'H{g}-transfer.json')['output_sha256']
        u=np.load(f)
        xy=u['coordinates']
        assert len(xy)==len(u['values'])
        v=np.zeros((len(xy),2),dtype=np.int64)
        v[:,j]=u['values'][:,0]
        frames.append(xy)
        values.append(v)
    coords=np.concatenate(frames).astype('<u4')
    v=np.concatenate(values)
    coords.tofile(out/'source-keys.u32')
    a=np.fromfile(source/'A3-words.u32',dtype='<u4')
    keep=np.isin(np.bitwise_count(a),[22,24])
    a[keep].tofile(out/'A3-words.u32')
    (out/'B-imag.i32').write_bytes((source/'B-imag.i32').read_bytes())
    tags=('D25','E25','D23','E23')
    A={k:S[k] for k in ['A3_rows',*(f'{t}{x}' for t in tags
         for x in ('_by_word','_by_word_valid','_row_count')),
         'DA25_inputs','DA25_inputs_valid','DA23_inputs','DA23_inputs_valid']}
    A['A3_by_word']=S['A3_by_word'][keep]
    A['A3_by_word_valid']=S['A3_by_word_valid'][keep]
    p=out/'extension-packet.npz'
    np.savez_compressed(p,values=v,**A)
    sw,vw,*_=action_basis(json.loads(fixture.read_text()))
    order=[u for u in combinations_with_replacement(range(11),2) if 8 not in u]
    assert np.array_equal(np.array(order),W['metric_chart_fields'])
    R=stage_coords(halves(sw,10),[sumw(vw,u) for u in order],22,5)
    where={k:W[k] for k in ('VI','VI_div','metric_chart_fields')}
    where['Metric22']=R
    M=metric_bank(results,old_stage,old_kernel,coords,where,out,labels=('Metric22',))
    record=dict(schema='11d-frozen-Maxwell-D23-two-new-exact-source-columns-v1',
                packet_sha256=sha(p),metric_sha256=sha(out/'metric-gauge.npz'),
                weighted_sha256=sha(weights),source_coordinates=len(v),
                metric22=M,full_A3_words=int(keep.sum()),new_columns=['H19','H21'],
                zero_by_grade=['top','upper','D29','E29','D27','E27','Metric26','Metric24'])
    (out/'extension-stage.json').write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    print(record,flush=True)


def gpu(prior,bank,root,weights):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays,cartan_operator,gpu_a,gpu_d,gpu_metric
    meta=J(root/'extension-stage.json')
    assert meta['packet_sha256']==sha(root/'extension-packet.npz')
    assert meta['weighted_sha256']==sha(weights)
    assert meta['metric_sha256']==sha(root/'metric-gauge.npz')
    S=all_arrays(prior/'stage.npz'); W=all_arrays(weights); U=all_arrays(root/'extension-packet.npz')
    Q=all_arrays(prior/'raw-DA3-primitive-curl.npz')
    ids=np.repeat(np.arange(5280),np.diff(Q['offsets'].astype(np.int64)))
    E=np.load(prior/'Euler-banks.npz')['Rarita']
    p,i=257,16
    d=Device(p,i);d.mark('initial')
    C,_=d.matrix(prior,S,bank)
    V=d.g(W['V3I'],int(W['V3I_div']))
    for j in range(0,C.shape[1],8192):
        w=C[:,j:j+8192].contiguous()
        C[:,j:j+8192]=d.center(d.dot(V,w,165*d.m**2))
    X=d.scalar(d.center(d.data(U['values']%p)))
    A=gpu_a(d,C,X,U,root)
    del C
    R=np.zeros((10560,5280),dtype=np.int16)
    R[Q['rows'],ids]=((Q['real']+i*Q['imag']+d.m)%p-d.m).astype(np.int16)
    D=cartan_operator(d,d.data(R),4,W)
    J0=cartan_operator(d,d.g(E),1,W)
    Z={k:gpu_d(d,D if k[0]=='D' else J0,A,U,k,'DA'+k[1:]+'_inputs')
       for k in ('D25','E25','D23','E23')}
    m,z=gpu_metric(d,X,root)
    assert z.shape[0]==0 and not torch.any(m[:,0]) # H19 has metric grade at most 20.
    Z['Metric22']=m
    f=root/'new-columns257.npz'
    np.savez_compressed(f,**{k:v.cpu().numpy().astype(np.int16) for k,v in Z.items()})
    (root/'new-columns-device.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-D23-extension-full-field-v1',prime=p,imag=i,
        stage_sha256=sha(root/'extension-stage.json'),residue_sha256=sha(f),
        rows={k:len(v) for k,v in Z.items()},nonzero_by_column={k:torch.count_nonzero(v,dim=0).tolist() for k,v in Z.items()}),
        indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='action',required=True)
    a=q.add_parser('stage')
    for k in ('results','fixture','source','weights','old_stage','old_kernel','new','out'):
        a.add_argument(k,type=Path)
    b=q.add_parser('gpu')
    for k in ('prior','bank','root','weights'):
        b.add_argument(k,type=Path)
    d=p.parse_args()
    if d.action=='stage':stage(d.results,d.fixture,d.source,d.weights,d.old_stage,d.old_kernel,d.new,d.out)
    else:gpu(d.prior,d.bank,d.root,d.weights)
