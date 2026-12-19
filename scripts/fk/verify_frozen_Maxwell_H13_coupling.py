#!/usr/bin/env python3
"""Check the two complete H13 bottom maps against the literal degree-17 equations."""
import argparse
from hashlib import file_digest
from itertools import combinations
from pathlib import Path
import json

import numpy as np


def sha(path):
    with path.open('rb') as f:
        return file_digest(f,'sha256').hexdigest()


def stage(fixture,prior,endpoint,frame,out):
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    from stage_frozen_Maxwell_weighted_rows import halves, stage_coords, sumw
    from stage_frozen_Maxwell_weighted_packet import arrow_buckets, buckets, rectang
    from count_frozen_Maxwell_top_packet import plus
    out.mkdir(parents=True,exist_ok=True)
    sw,vw,_,*_=action_basis(json.loads(fixture.read_text()))
    T=halves(sw,16)
    vw3=[sumw(vw,x) for x in combinations(range(11),3)]
    vw4=[sumw(vw,x) for x in combinations(range(11),4)]
    H=json.loads(frame.read_text())
    infile=endpoint/'source-keys.u32'
    assert H['frame_coordinate_sha256']==sha(infile)
    l,r=H['frame_coordinate_range']
    coords=np.fromfile(infile,dtype='<u4').reshape(-1,3)[l:r]
    X=np.asarray(H['complete_anchor_basis'],dtype=np.int64).T
    assert X.shape==(len(coords),2) and np.all(coords[:,2]==0)
    B=np.load(prior/'stage.npz')['B']
    assert not np.any(B[:,:,0])
    v=B[:,:,1].astype('<i4')
    a=stage_coords(T,vw3,16,9)
    d=stage_coords(T,[plus(x,y) for x in vw4 for y in sw],17,10)
    e=stage_coords(T,[plus(x,y) for x in vw for y in sw],17,10)
    b=buckets(a); c=buckets(d); f=buckets(e); words=sorted(c.keys()|f.keys())
    ab,abok=rectang(list(b.values()),2)
    L,Lok=rectang(arrow_buckets(a,words,v),3)
    D,Dok=rectang([c[w] for w in words],2)
    E,Eok=rectang([f[w] for w in words],2)
    s=json.loads((endpoint/'endpoint.json').read_text())
    find=np.flatnonzero(np.all(a==[s['bottom_PBW_word_mask'],s['A3_Cartan_form_row']],axis=1))
    assert len(find)==1
    coords.tofile(out/'source-keys.u32')
    np.array(list(b),dtype='<u4').tofile(out/'A3-words.u32')
    v.tofile(out/'B-imag.i32')
    np.savez_compressed(out/'bottom-packet.npz',values=X,A3_rows=a,A3_by_word=ab,A3_by_word_valid=abok,
                        DA_inputs=L,DA_inputs_valid=Lok,D17_by_word=D,D17_by_word_valid=Dok,
                        D17_row_count=len(d),E17_by_word=E,E17_by_word_valid=Eok,E17_row_count=len(e))
    r=dict(schema='11d-Maxwell-complete-H13-coupling-packet-v1',frame_basis_sha256=sha(frame),
           packet_sha256=sha(out/'bottom-packet.npz'),A16_rows=len(a),D17_rows=len(d),Rarita17_rows=len(e),
           bottom_row=int(find[0]),zero_metric_by_grade=True)
    (out/'coupling-stage.json').write_text(json.dumps(r,indent=2)+'\n')
    print(r,flush=True)


def gpu(prior,bank,root,weights):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays, cartan_operator, gpu_a, gpu_d
    r=json.loads((root/'coupling-stage.json').read_text())
    assert r['packet_sha256']==sha(root/'bottom-packet.npz')
    S=all_arrays(prior/'stage.npz'); G=all_arrays(weights); U=all_arrays(root/'bottom-packet.npz')
    raw=all_arrays(prior/'raw-DA3-primitive-curl.npz')
    cols=np.repeat(np.arange(5280),np.diff(raw['offsets'].astype(np.int64)))
    E=np.load(prior/'Euler-banks.npz')['Rarita']
    records=[]
    for p,i in ((257,16),(257,241),(241,64)):
        assert i*i%p==p-1
        d=Device(p,i)
        d.mark('initial')
        C,_=d.matrix(prior,S,bank)
        V=d.g(G['V3I'],int(G['V3I_div']))
        for k in range(0,C.shape[1],8192):
            w=C[:,k:k+8192].contiguous()
            C[:,k:k+8192]=d.center(d.dot(V,w,165*d.m**2))
        A=gpu_a(d,C,d.scalar(d.center(d.data(U['values']))),U,root)
        del C
        bottom=A[r['bottom_row']].cpu().numpy().astype(np.int64)%p
        assert np.array_equal(bottom,np.asarray([-675,90])%p)
        M=np.zeros((10560,5280),dtype=np.int16)
        M[raw['rows'],cols]=((raw['real']+i*raw['imag']+d.m)%p-d.m).astype(np.int16)
        X=cartan_operator(d,d.data(M),4,G)
        Y=cartan_operator(d,d.g(E),1,G)
        D17=gpu_d(d,X,A,U,'D17').cpu().numpy().astype(np.int64)%p
        E17=gpu_d(d,Y,A,U,'E17').cpu().numpy().astype(np.int64)%p
        mat=np.concatenate((D17,E17))
        possible=np.flatnonzero(np.any(mat!=0,axis=1))
        nonzero_minor=None
        if len(possible):
            j=int(possible[0])
            g=(mat[j,0]*mat[:,1]-mat[j,1]*mat[:,0])%p
            nz=np.flatnonzero(g)
            if len(nz):
                k=int(nz[0])
                nonzero_minor=dict(rows=[j,k],entries=mat[[j,k]].tolist(),residue=int(g[k]))
        rc=2 if nonzero_minor else bool(len(possible))
        rec=dict(prime=p,imag=i,constraint_rank=int(rc),nonzero_minor=nonzero_minor,bottom=bottom.tolist(),
                 nonzero_D17_rows=int(np.count_nonzero(np.any(D17,axis=1))),
                 nonzero_E17_rows=int(np.count_nonzero(np.any(E17,axis=1))))
        records.append(rec)
        d.mark('lower_complete')
    passq=any(m['constraint_rank']==2 for m in records)
    (root/'H13-coupling-receipt.json').write_text(json.dumps(dict(
        schema='11d-Maxwell-complete-H13-coupling-receipt-v1',characteristic_zero_constraint_rank=2 if passq else None,
        blocks=[r['D17_rows'],r['Rarita17_rows']],zero_metric_by_grade=True,fields=records,
        scope='A rank-two field minor on the two exact columns proves the complete H13 bottom-only correction cannot preserve both literal degree-17 constraints.'),indent=2)+'\n')
    print(records,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    c=p.add_subparsers(dest='action',required=True)
    a=c.add_parser('stage')
    for k in ('fixture','prior','endpoint','frame','out'):a.add_argument(k,type=Path)
    b=c.add_parser('gpu')
    for k in ('prior','bank','root','weights'):b.add_argument(k,type=Path)
    a=p.parse_args()
    if a.action=='stage':stage(a.fixture,a.prior,a.endpoint,a.frame,a.out)
    else:gpu(a.prior,a.bank,a.root,a.weights)
