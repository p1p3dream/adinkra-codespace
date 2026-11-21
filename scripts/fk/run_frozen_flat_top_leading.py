#!/usr/bin/env python3
"""Exact metric rows and GPU A3 rank inputs for the leading flat-gauge test."""
import argparse
from hashlib import sha256
from itertools import combinations
import json
from math import lcm
from pathlib import Path

import numpy as np


def sh(p):
    with p.open('rb') as f:
        from hashlib import file_digest
        return file_digest(f,'sha256').hexdigest()


def load(p):
    return json.loads(p.read_bytes())


def put(p,x):
    p.write_text(json.dumps(x,indent=2,sort_keys=True)+'\n')


def stage(root,base,prior,out):
    from stage_frozen_Maxwell_top_intertwiners import action_basis,FULL
    from stage_frozen_Maxwell_weighted_rows import encode,wedge
    from stage_frozen_Maxwell_weighted_packet import metric_bank_from_fixtures
    out.mkdir(parents=True,exist_ok=True)
    a=root/'physical-fk-pure-primitive-source-20261119'
    data={k:load(a/f) for k,f in (('Clifford','null-clifford-section-complete-fixture.json'),
                                 ('literal_metric','null-metric-clifford-fixture.json'))}
    f=base/'exact-leading-sources.npz'; c=load(base/'exact-leading-sources.json')
    l=load(base/'layout.json')
    assert c['source_sha256']==sh(f) and c['layout_sha256']==sh(base/'layout.json')
    A=np.load(f);L=np.load(base/'flat-top-layout.npz')
    assert l['layout_sha256']==sh(base/'flat-top-layout.npz')
    Z=np.load(prior)
    assert not Z['B'][...,0].any()
    keys=A['source_keys'];X=A['X']; assert X.shape==(2962,21)
    _,_,_,_,_,V,_=action_basis(data['Clifford'])
    Vd=V.conj().T/np.sum(np.abs(V)**2,axis=0).round()[:,None]
    vd,vd_den=encode(Vd);t,n=encode(wedge(Vd,3))
    top_index=list(combinations(range(11),3)).index((1,3,8))
    assert L['A32'].tolist()==[[FULL,top_index]]
    labels=('Metric32','Metric30')
    W={'VI':vd,'VI_div':vd_den,'metric_chart_fields':L['metric_chart_fields'],
       **{k:L[k] for k in labels}}
    metric=metric_bank_from_fixtures(data,keys,W,out,labels)
    M=np.load(out/'metric-gauge.npz')
    h=[]
    for i,j in zip(M['offsets'][:-1],M['offsets'][1:],strict=True):
        y=X[M['indices'][i:j]].astype(object)
        z0=M['real'][i:j].astype(object)@y
        z1=M['imag'][i:j].astype(object)@y
        h.append([[int(v),int(u)] for v,u in zip(z0,z1,strict=True)])
    assert len(h)==51
    put(out/'metric-exact.json',dict(denominator=int(M['denominator']),rows=h,
                    size=metric,metric_bank_sha256=sh(out/'metric-gauge.npz')))
    keys.astype('<u4').tofile(out/'source-keys.u32')
    Z['B'][...,1].astype('<i4').tofile(out/'B-imag.i32')
    np.asarray([FULL],dtype='<u4').tofile(out/'A3-words.u32')
    np.savez_compressed(out/'top-input.npz',X=X,cartan_three_form=t[top_index],cartan_three_den=n)
    put(out/'top-stage.json',dict(inputs={p.name:sh(p) for p in
           (prior,f,base/'layout.json',base/'flat-top-layout.npz')},
           output_sha256={p.name:sh(p) for p in out.iterdir() if p.is_file()},
           source_maximum_absolute_integer=int(np.abs(X).max()),source_columns=21,metric_rows=51))


def gpu(prior,out):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device,TRI,PAIR,N
    from run_frozen_Maxwell_weighted_gpu import gpu_a
    f=out/'top-stage.json';s=load(f)
    for k,v in s['output_sha256'].items():
        assert sh(out/k)==v
    assert sh(prior/'stage.npz')==s['inputs']['prior-stage.npz']
    Z=np.load(prior/'stage.npz');L=np.load(out/'top-input.npz')
    X=L['X'];vt=L['cartan_three_form'];dv=int(L['cartan_three_den'])
    di=int(Z['div'])
    raw=[prior/k for k in ('cube-raw.i16','linear-raw.i32','scale-raw.i32')]
    C=np.memmap(raw[0],dtype='<i2',mode='r',shape=(165,N,len(TRI)))
    H=np.fromfile(raw[1],dtype='<i4').reshape(165,N,32,2)
    S=np.fromfile(raw[2],dtype='<i4').reshape(165,len(PAIR)+1,2)
    wanted=np.flatnonzero(vt.any(axis=1))
    nsource=sum(int(np.abs(vt[k]).sum()) for k in wanted)
    src=lambda v:int(np.abs(v.astype(np.int64)).sum(axis=-1).max())
    denom=lcm(di**3*dv,2*di*dv,2*di**2*dv,4*dv)
    sw=int(np.abs(Z['S_inv'].astype(np.int64)).sum(axis=(0,2)).max())
    hh=int(np.abs(Z['H'].astype(np.int64)).sum(axis=(0,2)).max())
    # Maximum Gaussian L1 numerator of a single Cartan bank slot.
    cap=max(max(int(np.abs(C[k].astype(np.int64)).max()) for k in wanted)
                   *sw**3*hh*nsource*(denom//(di**3*dv)),
            src(H[wanted])*sw*hh*nsource*(denom//(2*di*dv)),
            src(S[wanted,:-1])*sw**2*nsource*(denom//(2*di**2*dv)),
            src(S[wanted,-1])*nsource*(denom//(4*dv)))
    routes=np.fromfile(out/'A3-route-offsets.u64',dtype='<u8')
    assert len(routes)==2 and int(routes[-1])>0
    bound=int(cap)*int(routes[-1])*4096**3*int(np.abs(X).max())
    packet={'A3_rows':np.zeros((1,2),dtype=np.int64),
            'A3_by_word':np.array([[[0,0]]],dtype=np.int64),'A3_by_word_valid':np.ones((1,1),dtype=bool)}
    def one(p,i,control=False):
        d=Device(p,i,wide=(p!=257))
        u=d.g(Z['S_inv'],di); b=d.g(Z['H']).T.contiguous(); v=d.g(vt,dv)
        def mix(array,den=1,complex_value=False):
            z=0
            for k in wanted:
                w=d.g(array[k],den) if complex_value else d.data(array[k]).to(torch.int64)
                z=d.center(z+w*v[k])
            return z
        cube=mix(C); w3=d.wedge(u,3)
        if d.wide:
            q3=d.center(d.dot(cube,w3,len(TRI)*d.m**2))
        else:
            q3=torch.zeros((N,len(TRI)),device='cuda',dtype=torch.float32)
            for k in range(0,len(TRI),512):
                z=d.center(d.dot(cube[:,k:k+512],w3[k:k+512],512*d.m**2))
                q3=d.center(q3+z)
        q3=d.center(d.dot(b,q3,N*d.m**2))
        q1=d.center(d.dot(mix(H,2,True),u.T,32*d.m**2))
        q1=d.center(d.dot(b,q1,N*d.m**2))
        s2=mix(S[:,:-1],2,True)
        q2=d.center(d.dot(s2[None,:],d.wedge(u,2),len(PAIR)*d.m**2))
        q0=mix(S[:,-1],4,True)
        B=d.scalar(torch.cat([t.reshape(-1) for t in (q3,q1,q2,q0)])[None,:])
        T=d.center(d.data(X).to(d.word_dtype))
        A=gpu_a(d,B,T,packet,out)
        if control:
            C0,_=d.matrix(prior,Z,prior)
            # Contract the actual full Cartesian bank after all rotations.
            t=d.center(d.dot(v[None,:],C0,165*d.m**2))
            assert torch.equal(d.center(t-B),torch.zeros_like(B))
            op=t[0].cpu().numpy().astype(np.int64)
            routes=np.fromfile(out/'A3-routes.bin',dtype='<i4').reshape(-1,3)
            code=routes[:,2].astype(np.int64)
            phase=np.array([int(np.sign(k))*pow(4096*i,abs(int(k))-1,p) if k else 0
                            for k in code],dtype=np.int64)
            ref=((op[routes[:,0]]*phase)%p) @ (X[routes[:,1]]%p)%p
            assert ref.tolist()==[int(k)%p for k in A[0].cpu().tolist()]
        return [int(k)*denom%p for k in A[0].cpu().tolist()],d.max_dot_bound
    y,b=one(257,16,True)
    answers=[dict(prime=257,imag=16,values=y,max_dot_bound=b,all_cartesian_bank_control=True,
                  independent_host_route_sum=True)]
    ans=[]
    product=1
    for p in range(2092801,2**21,4):
        if any(p%k==0 for k in range(3,int(p**.5)+1,2)): continue
        if denom%p==0: continue
        i=next(z for a in range(2,100) if (z:=pow(a,(p-1)//4,p))**2%p==p-1)
        for j in (i,p-i):
            x,b=one(p,j)
            ans.append(dict(prime=p,imag=j,values=x,max_dot_bound=b))
        product*=p
        if product>2*bound:break
    assert product>2*bound
    put(out/'A32-fields.json',dict(cleared_denominator=denom,absolute_numerator_bound=str(bound),
        prime_product=str(product),operator_sha256={p.name:sh(p) for p in raw},
        stage_sha256=sh(f),canary=answers[0],fields=ans,
        maximum_literal_term_bank_bound=int(cap),auth_routes_sha256=sh(out/'A3-routes.bin')))


def solve(out):
    from collections import defaultdict
    from fractions import Fraction as Q
    from reconstruct_frozen_Maxwell_degree31 import evaluate,numbers
    from solve_frozen_Maxwell_global_metric_bands import gdiv,gmul,gsub,nonzero

    f=out/'A32-fields.json'; m=out/'metric-exact.json'; s=out/'top-stage.json'
    F=load(f); M=load(m); S=load(s)
    assert F['stage_sha256']==sh(s)
    assert F['auth_routes_sha256']==sh(out/'A3-routes.bin')
    assert S['output_sha256'][m.name]==sh(m)
    D=F['cleared_denominator']; bound=int(F['absolute_numerator_bound'])
    fields=defaultdict(list)
    for x in F['fields']: fields[x['prime']].append(x)
    rr=[0]*21; ii=[0]*21; product=1
    for p,pair in fields.items():
        a,b=pair; i=a['imag']
        assert i*i%p==p-1 and (i+b['imag'])%p==0 and D%p
        u=pow(2,-1,p); v=pow(2*i,-1,p); inv=pow(product,-1,p)
        for j,(x,y) in enumerate(zip(a['values'],b['values'],strict=True)):
            rr[j]+=product*(((x+y)*u-rr[j])*inv%p)
            ii[j]+=product*(((x-y)*v-ii[j])*inv%p)
        product*=p
    assert product==int(F['prime_product']) and product>2*bound
    signed=lambda w:w-product if 2*w>product else w
    top=[(signed(a),signed(b)) for a,b in zip(rr,ii,strict=True)]
    assert max(abs(v) for w in top for v in w)<=bound
    for x in [F['canary'],*F['fields']]:
        assert [(a+x['imag']*b)%x['prime'] for a,b in top]==x['values']

    Z=(Q(0),Q(0))
    piv={}
    def reduce(row):
        for j,p in sorted(piv.items()):
            c=row[j]
            if nonzero(c): row=[gsub(a,gmul(c,b)) for a,b in zip(row,p,strict=True)]
        return row
    metric=[[tuple(map(Q,w)) for w in row] for row in M['rows']]
    assert len(metric)==51 and all(len(row)==21 for row in metric)
    indices=[]
    for k,row in enumerate(metric):
        r=reduce(row)
        j=next((j for j,c in enumerate(r) if nonzero(c)),None)
        if j is not None:
            piv[j]=[gdiv(a,r[j]) for a in r]
            indices.append(k)
    t=[(Q(a,D),Q(b,D)) for a,b in top]
    reduced=reduce(t)
    k=next((j for j,c in enumerate(reduced) if nonzero(c)),None)
    witness=None
    if k is not None:
        assert k not in piv
        x={k:gdiv((Q(2),Q(0)),reduced[k])}
        for j,row in sorted(piv.items(),reverse=True):
            x[j]=gsub(Z,evaluate(row,x))
        assert all(evaluate(row,x)==Z for row in metric)
        assert evaluate(t,x)==(Q(2),Q(0))
        witness=numbers(x)
    put(out/'leading-exact.json',dict(metric_rank=len(piv),rank_with_top=len(piv)+(k is not None),
        source_columns=21,leading_rows=52,metric_independent_rows=indices,
        metric_pivot_columns=sorted(piv),top_numerators=top,top_denominator=D,
        metric_denominator=M['denominator'],normalized_leading_witness=witness,
        input_sha256={p.name:sh(p) for p in (f,m,s)},complete_global_lift=False))


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    b=a.add_subparsers(dest='action',required=True)
    for n,args in (('stage',('root','base','prior','out')),('gpu',('prior','out')),('solve',('out',))):
        x=b.add_parser(n)
        for k in args:x.add_argument(k,type=Path)
    v=vars(a.parse_args())
    globals()[v.pop('action')](**v)
