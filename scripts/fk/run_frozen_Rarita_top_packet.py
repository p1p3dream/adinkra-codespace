#!/usr/bin/env python3
"""Evaluate the full exact source class of the rotated Rarita top face."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np

from frozen_Maxwell_signed_limbs import reduce_signed
from run_frozen_Maxwell_complete_packet import J,sha,P
from seal_frozen_Maxwell_B5_frame import dump

LAMBDA=(1,3,1,3,1)


def stage(fixture,weights,prior,anchors,scales,selector,out,endpoint='top'):
    from stage_frozen_Maxwell_top_intertwiners import action_basis,gamma_matrices
    from stage_frozen_Maxwell_weighted_rows import halves,stage_coords,sumw
    from stage_frozen_Maxwell_weighted_packet import arrow_buckets,buckets,rectang
    from frozen_Maxwell_signed_limbs import decode_signed, encode_signed
    C=J(fixture)
    S=np.load(prior/'stage.npz')
    B=S['B'];assert not B[...,0].any();B=B[...,1]
    sw,vw,_,_,Spin,V,_=action_basis(C)
    T=halves(sw,16 if endpoint=='bottom' else 2)
    form3=[sumw(vw,q) for q in combinations(range(11),3)]
    psi_weights=[tuple(a+b for a,b in zip(v,s,strict=True)) for v in vw for s in sw]
    pgrade=32 if endpoint=='top' else 16
    adegs=(31,) if endpoint=='top' else (17,15)
    A=np.concatenate([stage_coords(T,form3,r,(35-r)//2,LAMBDA) for r in adegs])
    m=stage_coords(T,psi_weights,pgrade,(36-pgrade)//2,LAMBDA)
    m=m[m[:,1]//32!=8]
    rad=sum(1<<j for j,w in enumerate(sw) if w[3]==-1)
    assert len(m)==1 and int(m[0,0])==((1<<32)-1 if endpoint=='top' else rad)
    v,s=divmod(int(m[0,1]),32)
    assert v==3 and sw[s]==(1,1,1,-1,1)
    g=gamma_matrices(C); gamma=g*np.array([-1]+[1]*10)[:,None,None]
    p=V[:,8];q=V[:,v];u=Spin[:,s]
    pc=np.einsum('a,aij->ij',p,gamma);qc=np.einsum('a,aij->ij',q,gamma)
    assert not (pc@u).any() and not(qc@u).any()
    assert (p*np.array([-1]+[1]*10))@q==0 and np.any(np.outer(p,q)-np.outer(q,p))
    words=list(buckets(A)); w,ok=rectang(list(buckets(A).values()),2)
    d,dv=rectang(arrow_buckets(A,[int(m[0,0])],B),3)
    M,Mv=rectang([[ (int(m[0,1]),0) ]],2)
    pieces=[];detail=[]
    for r in ((30,28) if endpoint=='top' else (14,)):
        path=anchors/f'Rarita-matter-H{r}'
        z=J(path/f'H{r}-frame.json');f=path/f'H{r}-exact-frame.npz'
        assert sha(f)==z['complete_frame_sha256'] and z['sector']=='Rarita'
        a=np.load(f)
        values=decode_signed(a)
        pieces.append((a['coordinates'],values));detail.append((r,values.shape[1],sha(f)))
    D=J(scales/'literal-scale.json')
    assert D['sector']=='Rarita' and D['packet']=='matter' and D['fixture_sha256']==sha(fixture)
    for r in D['cases']:
        if endpoint!='top' or r['momentum_degree']>2:continue
        f=scales/r['operand'];assert sha(f)==r['sha256']
        q=np.load(f);p=np.zeros((len(q['masks']),3),np.uint32)
        p[:,0]=q['masks'];p[:,2]=1
        pieces.append((p,q['values']));detail.append((r['exterior_degree'],r['columns'],sha(f)))
    keys=np.concatenate([keys for keys,_ in pieces])
    n=sum(x.shape[1] for _,x in pieces)
    X=np.zeros((len(keys),n),dtype=object)
    r=c=0
    for z,x in pieces:
        p,q=x.shape; assert p==len(z)
        X[r:r+p,c:c+q]=x;r+=p;c+=q
    assert (r,c)==X.shape
    Q=selector/'metric-selector-bank.npz'
    assert J(selector/'metric-selector-bank.json')['operand_sha256']==sha(Q)
    out.mkdir(parents=True,exist_ok=True)
    keys.astype('<u4').tofile(out/'source-keys.u32')
    B.astype('<i4').tofile(out/'B-imag.i32')
    np.array(words,dtype='<u4').tofile(out/'A3-words.u32')
    f=out/'top-operands.npz'
    np.savez_compressed(f,A3_rows=A,A3_by_word=w,A3_by_word_valid=ok,
        DA_inputs=d,DA_inputs_valid=dv,psi_row_count=1,psi_by_word=M,psi_by_word_valid=Mv,
        psi540=np.load(Q)['psi540'],**encode_signed(X.flat,X.shape))
    dump(out/'top-stage.json',dict(schema='11d-frozen-Rarita-top-source-verdict-input-v1',
         output_psi_chart_label=int(m[0,1]),A3_rows=len(A),A3_words=len(words),inputs=n,
         endpoint=endpoint,exterior_degree=pgrade,
         weights_sha256=sha(weights),literal_generator_weight=LAMBDA,exact_source_blocks=detail,
         physical_top_vector_index=v,physical_top_spin_weight=sw[s],physical_top_gamma_trace_zero=True,
         input_data_hashes={a:sha(out/a) for a in ('B-imag.i32','A3-words.u32','source-keys.u32','top-operands.npz')}))
    print('Rarita',endpoint,'layout',len(A),'A3 rows',n,'exact source columns and one physical output',flush=True)


def gpu(prior,weights,out,p=257,i=16):
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import all_arrays,cartan_operator,gpu_a,gpu_d
    Z=J(out/'top-stage.json'); assert Z['weights_sha256']==sha(weights)
    for n,h in Z['input_data_hashes'].items():assert sha(out/n)==h
    W=all_arrays(weights); U=all_arrays(out/'top-operands.npz');S=all_arrays(prior/'stage.npz')
    D=Device(p,i);D.mark('initial')
    X=D.scalar(D.center(D.data(reduce_signed(U,p))))
    C,_=D.matrix(prior,S,prior)
    V=D.g(W['V3I'],int(W['V3I_div']))
    for j in range(0,C.shape[1],8192):
        a=C[:,j:j+8192].contiguous()
        C[:,j:j+8192]=D.center(D.dot(V,a,165*D.m**2))
    A=gpu_a(D,C,X,U,out);del C
    Q=D.center(D.data(U['psi540'].astype(np.int64)*pow(540,-1,p)))
    M=cartan_operator(D,Q,1,W)
    top=(gpu_d(D,M,A,U,'psi').cpu().numpy()[0].astype(np.int64)%p)
    hits=np.flatnonzero(top)
    G=out/f'top-{p}-{i}.npz';np.savez_compressed(G,top=top,A3=A.cpu().numpy().astype(np.int16))
    dump(out/f'top-{p}-{i}.json',dict(schema='11d-frozen-Rarita-top-actual-rank-v1',
         prime=p,imag=i,top_physical_rank=int(bool(len(hits))),nonzero_coefficients=len(hits),
         exterior_degree=Z['exterior_degree'],endpoint=Z['endpoint'],
         first_witness=[int(hits[0]),int(top[hits[0]])] if len(hits) else None,
         exact_rank_follows_if_nonzero='The entire source class is supplied over the rationals and the target has dimension one.',
         stage_sha256=sha(out/'top-stage.json'),coefficient_output_sha256=sha(G)))
    print('literal Rarita',Z['endpoint'],int(bool(len(hits))),'nonzeros',len(hits),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    q=p.add_subparsers(dest='act',required=True)
    for n,t in (('stage',('fixture','weights','prior','anchors','scales','selector','out')),
                ('gpu',('prior','weights','out'))):
        a=q.add_parser(n)
        for k in t:a.add_argument(k,type=Path)
        if n=='stage':a.add_argument('--endpoint',choices=('top','bottom'),default='top')
        if n=='gpu':
            a.add_argument('--p',type=int,default=257);a.add_argument('--i',type=int,default=16)
    a=vars(p.parse_args());globals()[a.pop('act')](**a)
