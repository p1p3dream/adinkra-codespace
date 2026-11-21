#!/usr/bin/env python3
"""Evaluate literal flat-gauge bands and verify a characteristic-zero lift."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from run_frozen_flat_top_leading import load,put,sh


def stage(root,anchor,prior,out,minimum_a,minimum_metric,test_source=None,field_source=None,
          literal_pivots=None,allow_zero_rhs=False):
    from stage_frozen_Maxwell_top_intertwiners import action_basis
    from stage_frozen_Maxwell_weighted_rows import encode,wedge
    from stage_frozen_Maxwell_weighted_packet import metric_bank_from_fixtures,rectang

    out.mkdir(parents=True,exist_ok=True)
    fixture=root/'physical-fk-pure-primitive-source-20261119'
    data={k:load(fixture/f) for k,f in (('Clifford','null-clifford-section-complete-fixture.json'),
          ('literal_metric','null-metric-clifford-fixture.json'))}
    f=anchor/'exact-leading-sources.npz'; c=load(anchor/'exact-leading-sources.json')
    l=load(anchor/'layout.json')
    assert c['source_sha256']==sh(f) and c['layout_sha256']==sh(anchor/'layout.json')
    assert l['layout_sha256']==sh(anchor/'flat-top-layout.npz')
    if test_source is not None:f=test_source
    assert field_source is None or (257<=field_source<=32749 and field_source%4==1
                                   and test_source is not None)
    S=np.load(f);keys=S['source_keys']; X=S['X']
    if field_source is not None:assert X.min()>=0 and X.max()<field_source
    if test_source is None:assert X.shape[1]==c['exact_basis_size']
    L=np.load(anchor/'flat-top-layout.npz'); Z=np.load(prior)
    assert not Z['B'][...,0].any()
    _,_,_,_,_,V,_=action_basis(data['Clifford'])
    W=V.conj().T/np.sum(np.abs(V)**2,axis=0).round()[:,None]
    vd,d=encode(W)
    t,n=encode(wedge(W,3))
    top=32-int(l.get('spinor',False))
    al=tuple(f'A{r}' for r in range(top,minimum_a-1,-2) if f'A{r}' in L)
    ml=tuple(f'Metric{r}' for r in range(top,minimum_metric-1,-2) if f'Metric{r}' in L)
    assert al and ml
    ac={k:L[k] for k in al}; mq={k:L[k] for k in ml}
    if any(l.get(f'pbw{g}_quadratic',False) for g in (28,29,30)):
        rhs={k:L['rhs_'+k] if 'rhs_'+k in L else np.zeros((len(ac[k]),2),dtype=np.int64) for k in al}
    else:
        rhs={k:np.zeros((len(ac[k]),2),dtype=np.int64) for k in al}
        rhs[al[0]][:]=L['normalized_top_rhs'] if 'normalized_top_rhs' in L else [[2,0]]
    if literal_pivots is not None:
        P=load(literal_pivots);m=sum(map(len,mq.values()));a=sum(map(len,ac.values()))
        assert [m+a,X.shape[1]]==P['original_shape'] and m==P['metric_rows'] and a==P['A3_rows']
        rows=np.asarray(P['pivot_rows']);assert np.array_equal(rows,np.unique(rows))
        def filter_groups(groups,ids,other=None):
            pos=0
            for name in groups:
                nxt=pos+len(groups[name])
                keep=ids[(pos<=ids)&(ids<nxt)]-pos
                groups[name]=groups[name][keep]
                if other is not None:other[name]=other[name][keep]
                pos=nxt
        filter_groups(mq,rows[rows<m])
        filter_groups(ac,rows[rows>=m]-m,rhs)
    a=np.concatenate(list(ac.values()))
    forms=np.unique(a[:,1])
    index={int(k):j for j,k in enumerate(forms)}
    b=defaultdict(list)
    for j,(m,k) in enumerate(a): b[int(m)].append((index[int(k)],j))
    entries,valid=rectang(list(b.values()),2)
    assert int(valid.sum())==len(a)
    dims=metric_bank_from_fixtures(data,keys,{'VI':vd,'VI_div':d,
             'metric_chart_fields':L['metric_chart_fields'],**mq},out,ml)
    keys.astype('<u4').tofile(out/'source-keys.u32')
    np.asarray(list(b),dtype='<u4').tofile(out/'A3-words.u32')
    Z['B'][...,1].astype('<i4').tofile(out/'B-imag.i32')
    R=np.concatenate(list(rhs.values()))
    assert np.any(R) or allow_zero_rhs
    assert not allow_zero_rhs or literal_pivots is not None
    np.savez_compressed(out/'operands.npz',X=X,rows=a,forms=forms,V3=t[forms],rhs=R,
          V3_den=n,A3_by_word=entries,A3_by_word_valid=valid)
    put(out/'band-stage.json',dict(prior_sha256=sh(prior),anchor_sha256=sh(anchor/'layout.json'),
          source_sha256=sh(f),A3={k:len(ac[k]) for k in al},metric={k:len(mq[k]) for k in ml},
          metric_dims=dims,sources=X.shape[1],words=len(b),forms=len(forms),maximum_target_grade=top,
          source_field_prime=field_source,
          literal_pivots_sha256=sh(literal_pivots) if literal_pivots is not None else None,
          complete_literal_layout=(not l.get('leading_only_layout',False) and
                                  len(a)==l['A3_rows'] and dims['shape'][0]==l['metric_rows']),
          output_sha256={k:sh(out/k) for k in ('source-keys.u32','A3-words.u32','B-imag.i32',
                                                'operands.npz','metric-gauge.npz')}))


def wide_cartan_bank(d,prior,Z,V,dv):
    import torch
    from run_frozen_Maxwell_degree31_gpu import TRI,PAIR,N
    di=int(Z['div'])
    C=np.memmap(prior/'cube-raw.i16',dtype='<i2',mode='r',shape=(165,N*len(TRI)))
    H=np.fromfile(prior/'linear-raw.i32',dtype='<i4').reshape(165,N*32,2)
    S=np.fromfile(prior/'scale-raw.i32',dtype='<i4').reshape(165,len(PAIR)+1,2)
    want=np.flatnonzero(V.any(axis=(0,2)))
    cin=torch.as_tensor(C[want],device='cuda')
    U=d.g(Z['S_inv'],di); W=d.wedge(U,3); W2=d.wedge(U,2)
    B=d.g(Z['H']).T.contiguous();v=d.g(V[:,want],dv); nform=len(V)
    O=torch.empty((nform,N*len(TRI)+N*32+len(PAIR)+1),device='cuda',dtype=torch.float64)
    for j in range(0,nform,4):
        a=v[j:j+4]; k=len(a); step=65536
        mix=torch.empty((k,N*len(TRI)),device='cuda',dtype=torch.float64)
        for u in range(0,mix.shape[1],step):
            sl=slice(u,u+step)
            mix[:,sl]=d.center(d.dot(a,cin[:,sl],len(want)*d.m**2))
        z=d.center(d.dot(mix.view(-1,len(TRI)),W,len(TRI)*d.m**2)).view(k,N,len(TRI))
        z=d.center(d.dot(B.expand(k,-1,-1),z,N*d.m**2,batch=True))
        O[j:j+k,:N*len(TRI)]=z.flatten(1)
    q1=d.center(d.dot(v,d.g(H[want],2),len(want)*d.m**2)).view(nform,N,32)
    q1=d.center(d.dot(q1.view(-1,32),U.T,32*d.m**2)).view(nform,N,32)
    q1=d.center(d.dot(B.expand(nform,-1,-1),q1,N*d.m**2,batch=True))
    O[:,N*len(TRI):N*len(TRI)+N*32]=q1.flatten(1)
    q2=d.center(d.dot(v,d.g(S[want,:-1],2),len(want)*d.m**2))
    O[:,N*len(TRI)+N*32:-1]=d.center(d.dot(q2,W2,len(PAIR)*d.m**2))
    O[:,-1]=d.center(d.dot(v,d.g(S[want,-1],4)[:,None],len(want)*d.m**2)).flatten()
    d.mark('selective_wide_Cartan_operator')
    return O


def literal_metric_cuda(d,T,bank,out):
    import torch
    from run_frozen_Maxwell_weighted_gpu import gpu_metric
    p=d.p
    assert int(np.diff(bank['offsets']).max(initial=0))*d.m**2+d.m<d.dot_limit
    vals=gpu_metric(d,T,out,bank,all_sectors=True)
    inv=pow(int(bank['denominator']),-1,p)
    v=torch.cat(vals).to(torch.int64)
    return ((v*inv)%p).cpu().numpy()


def gpu(prior,out,prime=257,imag_sign=1,gpu_metric_rows=False,raw_field_output=False):
    import torch
    from run_frozen_Maxwell_degree31_gpu import Device
    from run_frozen_Maxwell_weighted_gpu import gpu_a

    f=out/'band-stage.json';s=load(f)
    assert sh(prior/'stage.npz')==s['prior_sha256']
    for k,v in s['output_sha256'].items(): assert sh(out/k)==v
    Z=np.load(prior/'stage.npz');Q=np.load(out/'operands.npz')
    p=prime
    assert 257<=p<2**21 and p%4==1 and all(p%k for k in range(3,int(p**0.5)+1,2))
    i=next(j for j in range(1,p) if j*j%p==p-1)
    i=i*imag_sign%p
    assert imag_sign in (-1,1)
    assert s.get('source_field_prime') in (None,p)
    d=Device(p,i,wide=p>359)
    if d.wide:
        C=wide_cartan_bank(d,prior,Z,Q['V3'],int(Q['V3_den']))
    else:
        C,_=d.matrix(prior,Z,prior)
        V=d.g(Q['V3'],int(Q['V3_den']))
        # Accumulate in exact FP32 before the reduction to half inputs for CUDA.
        C=d.scalar(d.center(d.dot(V,C,C.shape[0]*d.m**2)))
        del V
    T=d.data((Q['X']%p).astype(np.int32))
    T=d.center(T)
    A=gpu_a(d,C,T,{'A3_rows':Q['rows'],'A3_by_word':Q['A3_by_word'],
                   'A3_by_word_valid':Q['A3_by_word_valid']},out).cpu().numpy()%p
    G=np.load(out/'metric-gauge.npz')
    if gpu_metric_rows:
        del C
        M=literal_metric_cuda(d,T,G,out)
    else:
        # Independent host metric check using pre-reduced int64 terms.
        U=np.asarray((G['real']%p+i*(G['imag']%p))%p,dtype=np.int64)
        X=np.asarray(Q['X']%p,dtype=np.int64)
        ix=G['indices']; off=G['offsets']
        M=np.zeros((len(off)-1,X.shape[1]),dtype=np.int64)
        for j in np.flatnonzero(np.diff(off)):
            a,b=off[j:j+2]
            M[j]=(U[a:b] @ X[ix[a:b]])%p
        M=M*pow(int(G['denominator']),-1,p)%p
    name=f'band-mod{p}.npz'
    if raw_field_output:
        rep=np.uint16 if p<=65536 else np.uint32
        np.savez(out/name,A3=A.astype(rep),metric=M.astype(rep))
    else:
        np.savez_compressed(out/name,A3=A,metric=M)
    put(out/'band-device.json',dict(input_sha256=sh(f),routes_sha256=sh(out/'A3-routes.bin'),
        output_sha256=sh(out/name),prime=p,imag=i,maximum_cuda_dot_bound=d.max_dot_bound,
        A3_shape=list(A.shape),metric_shape=list(M.shape),device_timestamps=d.events,
        metric_cuda=bool(gpu_metric_rows),uncompressed_field_output=bool(raw_field_output)))


def rank(out,leading):
    from reconstruct_frozen_Maxwell_degree31 import independent

    F=load(out/'band-device.json');S=load(out/'band-stage.json')
    assert F['output_sha256']==sh(out/'band-mod257.npz')
    assert F['input_sha256']==sh(out/'band-stage.json')
    p,i=F['prime'],F['imag']
    Q=np.load(out/'band-mod257.npz'); L=load(leading)
    A,M=Q['A3'],Q['metric']
    assert A.shape[1]==M.shape[1]==S['sources'] and len(A) and len(M)>=51
    ref=np.array([(x+i*y)%p for x,y in L['top_numerators']])*pow(L['top_denominator'],-1,p)%p
    assert np.array_equal(A[0,:len(ref)],ref) and not np.any(A[0,len(ref):])
    checks=[]
    def test(tag,m):
        r,c=independent(m,p=p)
        x,y=independent(np.vstack((m,A[:1])),p=p)
        checks.append(dict(test=tag,rows=len(m)+1,zero_rhs_rank=len(r),
                           rank_with_top=len(x),top_available_in_split_field=len(x)>len(r),
                           independent_rows_with_top=x,pivot_columns_with_top=y))
    apos=mpos=0
    for r in range(32,15,-2):
        if f'Metric{r}' in S['metric']:mpos+=S['metric'][f'Metric{r}']
        if f'A{r}' in S['A3']:apos+=S['A3'][f'A{r}']
        test(f'exterior_through_{r}',np.vstack((M[:mpos],A[1:apos])))
        if apos==len(A) and mpos==len(M): break
    put(out/'band-rank.json',dict(stage_sha256=sh(out/'band-stage.json'),
          device_sha256=sh(out/'band-device.json'),exact_top_receipt_sha256=sh(leading),
          leading_row_parity=True,checks=checks,
          scope='Finite-field diagnostic only, not characteristic-zero consistency or inconsistency.'))
    print(json.dumps(checks,sort_keys=True),flush=True)


class AugmentedBands:
    """Incremental exact field rank with vectorized row updates."""
    def __init__(self,p,width):
        self.p=p
        self.width=width
        self.pivots=[]
        self.rows=[]
        self.cols=[]

    def feed(self,m,rhs,ids):
        X=np.column_stack((m,rhs)).astype(np.int32)%self.p
        ix=np.flatnonzero(np.any(X,axis=1)); X=X[ix]; ids=ids[ix]
        for k,y in self.pivots:
            use=np.flatnonzero(X[:,k])
            X[use]=(X[use]-X[use,k,None]*y)%self.p
        while len(X):
            ix=np.flatnonzero(np.any(X,axis=1))
            if not len(ix):break
            if len(ix)!=len(X):
                X=X[ix];ids=ids[ix]
            k=int(np.flatnonzero(X[0])[0])
            y=(X[0]*pow(int(X[0,k]),-1,self.p))%self.p
            self.pivots.append((k,y))
            if k!=self.width:
                self.rows.append(int(ids[0]))
                self.cols.append(k)
            X=X[1:];ids=ids[1:]
            use=np.flatnonzero(X[:,k])
            X[use]=(X[use]-X[use,k,None]*y)%self.p


def rank_spinor(out):
    f=out/'band-device.json';F=load(f)
    mod=out/f"band-mod{F['prime']}.npz"
    assert F['output_sha256']==sh(mod)
    assert F['input_sha256']==sh(out/'band-stage.json')
    s=load(out/'band-stage.json')
    top=s['maximum_target_grade']
    assert s['output_sha256']['operands.npz']==sh(out/'operands.npz')
    U=np.load(out/'operands.npz')['rhs']; v=U[:,0].astype(np.int64)+F['imag']*U[:,1]
    Q=np.load(mod); p=F['prime']
    A,M=Q['A3'],Q['metric']
    apos=mpos=0; checks=[]
    system=AugmentedBands(p,A.shape[1])
    for r in range(top,12,-2):
        a0,m0=apos,mpos
        apos+=s['A3'].get(f'A{r}',0); mpos+=s['metric'].get(f'Metric{r}',0)
        system.feed(M[m0:mpos],np.zeros(mpos-m0,dtype=np.int32),np.arange(m0,mpos))
        system.feed(A[a0:apos],v[a0:apos],len(M)+np.arange(a0,apos))
        rk,aug=len(system.rows),len(system.pivots)
        checks.append(dict(exterior_grade=r,rows=mpos+apos,rank=rk,augmented_rank=aug,
                           compatible_in_split_field=rk==aug,
                           independent_rows=system.rows.copy(),pivot_columns=sorted(system.cols)))
        if apos==len(A) and mpos==len(M):break
    assert apos==len(A) and mpos==len(M)
    put(out/'spinor-band-rank.json',dict(source_width=A.shape[1],checks=checks,device_sha256=sh(f),
        scope='Finite-field diagnostic only. An inconsistent split-field system requires an independent exact upper bound to exclude characteristic-zero lifts.'))
    print(json.dumps(checks,sort_keys=True),flush=True)


def field_witness(out):
    d=load(out/'band-device.json'); s=load(out/'band-stage.json'); h=load(out/'spinor-band-rank.json')
    assert d['input_sha256']==sh(out/'band-stage.json') and h['device_sha256']==sh(out/'band-device.json')
    mod=out/f"band-mod{d['prime']}.npz"
    assert d['output_sha256']==sh(mod)
    assert s['output_sha256']['operands.npz']==sh(out/'operands.npz')
    p=d['prime']; i=d['imag']; assert s.get('source_field_prime') in (None,p)
    Q=np.load(mod); O=np.load(out/'operands.npz')
    A=np.vstack((Q['metric'],Q['A3'])).astype(np.int32)
    R=O['rhs']; b=np.concatenate((np.zeros(len(Q['metric']),dtype=np.int32),
                        (R[:,0]+i*R[:,1]).astype(np.int32)))%p
    z=h['checks'][-1]; assert z['compatible_in_split_field'] and z['rows']==len(A)
    row=z['independent_rows']; col=z['pivot_columns']
    U=np.column_stack((A[np.ix_(row,col)],b[row]))%p
    n=len(row); assert U.shape==(n,n+1)
    for k in range(n):
        j=k+int(np.flatnonzero(U[k:,k])[0])
        U[[j,k]]=U[[k,j]]
        u=U[k]*pow(int(U[k,k]),-1,p)%p
        U=(U-U[:,k,None]*u)%p
        U[k]=u
    x=np.zeros(A.shape[1],dtype=np.int32); x[col]=U[:,-1]
    # With p=257 and the given width, the dot stays inside int32.
    assert ((p-1)**2)*len(x)<2**31
    assert not np.any((A@x-b)%p)
    Y=O['X'].astype(np.int32); y=(Y@x)%p
    dst=out/'weighted-field-source.npz'
    key=np.fromfile(out/'source-keys.u32',dtype='<u4').reshape(-1,3)
    np.savez_compressed(dst,source_keys=key[y!=0],X=y[y!=0,None])
    put(out/'field-exact-witness.json',dict(prime=p,
        exact_in_this_field=True,characteristic_zero_claim=False,
        rows=len(A),source_columns=len(x),lowest_tested_PBW_grade=z['exterior_grade'],
        coefficient_nonzero=[[j,int(t)] for j,t in enumerate(x) if t],
        weighted_source_coordinates=int(np.count_nonzero(y)),weighted_source_sha256=sh(dst),
        input_sha256={f:sh(out/f) for f in ('band-device.json','band-stage.json',
                                         'spinor-band-rank.json','operands.npz')}))


def gpu_exact(prior,out):
    """Use both embeddings at each split prime with a strict CRT bound."""
    import torch
    from math import lcm
    from run_frozen_Maxwell_degree31_gpu import Device,TRI,PAIR,N
    from run_frozen_Maxwell_weighted_gpu import gpu_a

    f=out/'band-stage.json';s=load(f)
    assert s.get('source_field_prime') is None,'cannot use a single-field source in rational reconstruction'
    assert sh(prior/'stage.npz')==s['prior_sha256']
    for k,v in s['output_sha256'].items(): assert sh(out/k)==v
    Z=np.load(prior/'stage.npz');Q=np.load(out/'operands.npz')
    X=Q['X']; V=Q['V3']; nform=len(V)
    di=int(Z['div']); dv=int(Q['V3_den'])
    raw=[prior/k for k in ('cube-raw.i16','linear-raw.i32','scale-raw.i32')]
    C=np.memmap(raw[0],dtype='<i2',mode='r',shape=(165,N*len(TRI)))
    H=np.fromfile(raw[1],dtype='<i4').reshape(165,N*32,2)
    S=np.fromfile(raw[2],dtype='<i4').reshape(165,len(PAIR)+1,2)
    want=np.flatnonzero(V.any(axis=(0,2)))
    den=lcm(di**3*dv,2*di*dv,2*di**2*dv,4*dv)
    l1=lambda a:int(np.abs(a.astype(np.int64)).sum(axis=-1).max())
    ns=int(np.abs(V.astype(np.int64)).sum(axis=(1,2)).max())
    sw=int(np.abs(Z['S_inv'].astype(np.int64)).sum(axis=(0,2)).max())
    hh=int(np.abs(Z['H'].astype(np.int64)).sum(axis=(0,2)).max())
    cap=max(max(int(np.abs(C[k].astype(np.int64)).max()) for k in want)
                   *sw**3*hh*ns*(den//(di**3*dv)),
            l1(H[want])*sw*hh*ns*(den//(2*di*dv)),
            l1(S[want,:-1])*sw**2*ns*(den//(2*di**2*dv)),
            l1(S[want,-1])*ns*(den//(4*dv)))
    nroute=int(np.diff(np.fromfile(out/'A3-route-offsets.u64',dtype='<u8')).max())
    bound=cap*nroute*4096**3*int(np.abs(X).max())
    cin=torch.as_tensor(C[want],device='cuda')
    packet={'A3_rows':Q['rows'],'A3_by_word':Q['A3_by_word'],
            'A3_by_word_valid':Q['A3_by_word_valid']}
    def one(p,i):
        d=Device(p,i,wide=True)
        U=d.g(Z['S_inv'],di); W=d.wedge(U,3); W2=d.wedge(U,2)
        B=d.g(Z['H']).T.contiguous()
        v=d.g(V[:,want],dv)
        O=torch.empty((nform,N*len(TRI)+N*32+len(PAIR)+1),device='cuda',dtype=torch.float64)
        # Mix the at-most-36 relevant Cartan forms before the costly spin
        # exterior rotation. Bound every FP64 integer product and accumulator.
        for j in range(0,nform,4):
            a=v[j:j+4]; k=len(a); step=65536
            mix=torch.empty((k,N*len(TRI)),device='cuda',dtype=torch.float64)
            for u in range(0,mix.shape[1],step):
                sl=slice(u,u+step)
                mix[:,sl]=d.center(d.dot(a,cin[:,sl],len(want)*d.m**2))
            z=d.center(d.dot(mix.view(-1,len(TRI)),W,len(TRI)*d.m**2)).view(k,N,len(TRI))
            z=d.center(d.dot(B.expand(k,-1,-1),z,N*d.m**2,batch=True))
            O[j:j+k,:N*len(TRI)]=z.flatten(1)
        q1=d.center(d.dot(v,d.g(H[want],2),len(want)*d.m**2)).view(nform,N,32)
        q1=d.center(d.dot(q1.view(-1,32),U.T,32*d.m**2)).view(nform,N,32)
        q1=d.center(d.dot(B.expand(nform,-1,-1),q1,N*d.m**2,batch=True))
        O[:,N*len(TRI):N*len(TRI)+N*32]=q1.flatten(1)
        q2=d.center(d.dot(v,d.g(S[want,:-1],2),len(want)*d.m**2))
        O[:,N*len(TRI)+N*32:-1]=d.center(d.dot(q2,W2,len(PAIR)*d.m**2))
        O[:,-1]=d.center(d.dot(v,d.g(S[want,-1],4)[:,None],len(want)*d.m**2)).flatten()
        A=gpu_a(d,O,d.center(d.data(X)),packet,out).cpu().numpy()
        return ((A*(den%p))%p).astype(np.int32),d.max_dot_bound
    fields=[]; product=1
    for p in range(2092801,2**21,4):
        if any(p%k==0 for k in range(3,int(p**.5)+1,2)) or den%p==0:continue
        i=next(z for a in range(2,100) if (z:=pow(a,(p-1)//4,p))**2%p==p-1)
        vals=[]; maxdots=[]
        for j in (i,p-i):
            a,b=one(p,j);vals.append(a);maxdots.append(b)
        dest=out/f'fields-{p}.npz'
        np.savez_compressed(dest,plus=vals[0],minus=vals[1])
        fields.append(dict(prime=p,imag=i,residues=dest.name,sha256=sh(dest),maximum_cuda_dot_bounds=maxdots))
        product*=p
        print('sealed split field',p,product.bit_length(),flush=True)
        if product>2*bound:break
    assert product>2*bound
    put(out/'exact-bands-device.json',dict(input_sha256=sh(f),routes_sha256=sh(out/'A3-routes.bin'),
        denominator=den,bound=str(bound),max_routes_per_word=nroute,prime_product=str(product),
        fields=fields,operator_sha256={p.name:sh(p) for p in raw}))


def read_exact(out):
    f=out/'exact-bands-device.json'; F=load(f)
    mod=np.load(out/'band-mod257.npz')
    b=out/'band-stage.json';s=load(b)
    assert F['input_sha256']==sh(b) and F['routes_sha256']==sh(out/'A3-routes.bin')
    shape=mod['A3'].shape; width=shape[1]
    rr=np.zeros(shape,dtype=object); ii=rr.copy()
    product=1
    for e in F['fields']:
        p=e['prime'];i=e['imag']; t=out/e['residues']
        assert i*i%p==p-1 and sh(t)==e['sha256']
        z=np.load(t);a=z['plus'].astype(np.int64);c=z['minus'].astype(np.int64)
        assert a.shape==c.shape==shape
        u=(a+c)*pow(2,-1,p)%p;v=(a-c)*pow(2*i,-1,p)%p
        inv=pow(product,-1,p)
        rr+=product*(((u-rr)*inv)%p)
        ii+=product*(((v-ii)*inv)%p)
        product*=p
    bound=int(F['bound']); assert product==int(F['prime_product']) and product>2*bound
    rr=np.where(rr>product//2,rr-product,rr)
    ii=np.where(ii>product//2,ii-product,ii)
    assert np.abs(rr).max()<=bound and np.abs(ii).max()<=bound
    assert np.array_equal((rr+16*ii)*pow(F['denominator'],-1,257)%257,mod['A3'])
    a=out/'operands.npz'; g=out/'metric-gauge.npz'
    assert sh(a)==s['output_sha256'][a.name] and sh(g)==s['output_sha256'][g.name]
    X=np.load(a)['X'].astype(object)
    M=np.load(g); ions=M['indices']
    off=M['offsets']; r0=M['real'].astype(object); i0=M['imag'].astype(object)
    mr=np.zeros((len(off)-1,X.shape[1]),dtype=object);mi=mr.copy()
    for j in np.flatnonzero(np.diff(off)):
        l,r=off[j:j+2]; y=X[ions[l:r]]
        mr[j]=r0[l:r]@y
        mi[j]=i0[l:r]@y
    assert np.array_equal((mr+16*mi)*pow(int(M['denominator']),-1,257)%257,mod['metric'])
    return rr,ii,mr,mi,F


def exact_witness(out):
    from math import lcm
    from reconstruct_frozen_Maxwell_degree31 import gaussian_solve

    rr,ii,mr,mi,F=read_exact(out)
    width=rr.shape[1]
    f=out/'exact-bands-device.json'; g=out/'metric-gauge.npz'; b=out/'band-stage.json'
    A=np.vstack((mr,rr[1:],rr[:1])); B=np.vstack((mi,ii[1:],ii[:1]))
    rfile=out/'band-rank.json'; ranks=load(rfile)
    dfile=out/'band-device.json'; d=load(dfile)
    assert ranks['stage_sha256']==sh(b) and ranks['device_sha256']==sh(dfile)
    assert d['output_sha256']==sh(out/'band-mod257.npz') and d['routes_sha256']==F['routes_sha256']
    S=ranks['checks'][-1]
    assert S['rows']==len(A) and S['top_available_in_split_field']
    rows=S['independent_rows_with_top']; cols=S['pivot_columns_with_top']
    assert rows[-1]==len(A)-1
    rhs=[(0,0)]*(len(rows)-1)+[(2*F['denominator'],0)]
    W=gaussian_solve([[(A[j,k],B[j,k]) for k in cols] for j in rows],rhs)
    n=lcm(*(z.denominator for x in W for z in x))
    ar=np.zeros(width,dtype=object); ai=ar.copy()
    for j,(a,b) in zip(cols,W,strict=True):ar[j]=int(a*n);ai[j]=int(b*n)
    er=A@ar-B@ai; ei=A@ai+B@ar
    er[-1]-=rhs[-1][0]*n
    failure=np.flatnonzero((er!=0)|(ei!=0))
    proposed=[[j,str(a),str(b)] for j,(a,b) in zip(cols,W,strict=True) if a or b]
    put(out/'exact-bands-witness.json',dict(rows=len(A),source_columns=width,
        A3_rows=len(rr),metric_rows=len(mr),all_residuals_zero=not len(failure),
        failing_rows=failure.tolist(),selected_lift_support=proposed,
        common_witness_denominator=n,A3_max_gaussian_numerator=int(max(np.abs(rr).max(),np.abs(ii).max())),
        input_sha256={k.name:sh(k) for k in (f,rfile,g,dfile)},mod257_full_matrix_parity=True))
    print('literal rows',len(A),'nonzero exact residuals',len(failure),flush=True)


def exact_spinor(out):
    from fractions import Fraction as Q
    from reconstruct_frozen_Maxwell_degree31 import evaluate,numbers
    from solve_frozen_Maxwell_global_metric_bands import gdiv,gmul,gsub,nonzero
    rr,ii,mr,mi,F=read_exact(out)
    w=rr.shape[1]; Z=(Q(0),Q(0))
    assert np.load(out/'operands.npz')['rhs'].shape==(len(rr),2)
    assert mr.shape[1]==w
    R=np.load(out/'operands.npz')['rhs']
    b=[Z]*len(mr)+[(Q(int(x)*F['denominator']),Q(int(y)*F['denominator'])) for x,y in R]
    a=np.vstack((mr,rr)); v=np.vstack((mi,ii))
    rows=[[ (Q(x),Q(y)) for x,y in zip(r,s,strict=True)] for r,s in zip(a,v,strict=True)]
    piv={}; failure=None
    for j,row in enumerate(rows):
        c=[*row,b[j]]; h={j:(Q(1),Q(0))}
        for k,(u,coeff) in sorted(piv.items()):
            t=c[k]
            if nonzero(t):
                c=[gsub(x,gmul(t,y)) for x,y in zip(c,u,strict=True)]
                for q,y in coeff.items():h[q]=gsub(h.get(q,Z),gmul(t,y))
        k=next((k for k,y in enumerate(c[:-1]) if nonzero(y)),None)
        if k is not None:
            piv[k]=([gdiv(y,c[k]) for y in c],{q:gdiv(y,c[k]) for q,y in h.items()})
        elif nonzero(c[-1]) and failure is None:
            failure={q:gdiv(y,c[-1]) for q,y in h.items()}
    if failure is not None:
        assert all(evaluate(row,failure)==Z for row in zip(*rows,strict=True))
        assert evaluate(b,failure)==(Q(1),Q(0))
    p=out/'exact-spinor-leading.json'
    put(p,dict(rows=len(rows),source_columns=w,exact_rank=len(piv),
        exact_augmented_rank=len(piv)+(failure is not None),
        inconsistency_certificate=numbers(failure) if failure else None,
        cleared_literal_A3_denominator=F['denominator'],mod257_full_matrix_parity=True,
        scaling='Each target row shares the denominator of its own output carrier.',
        input_sha256={k:sh(out/k) for k in ('exact-bands-device.json','band-stage.json','operands.npz','metric-gauge.npz')}))
    print(p.read_text(),flush=True)


def spinor_witness(out,prefix=False):
    from math import lcm
    from reconstruct_frozen_Maxwell_degree31 import gaussian_solve
    rr,ii,mr,mi,F=read_exact(out)
    A=np.vstack((mr,rr)); B=np.vstack((mi,ii))
    o=out/'operands.npz'; r=out/'spinor-band-rank.json'
    R=np.load(o)['rhs']; rank=load(r)
    assert rank['device_sha256']==sh(out/'band-device.json')
    s=rank['checks'][-1]
    assert s['rows']==len(A) and s['compatible_in_split_field']
    stage_receipt=load(out/'band-stage.json')
    complete=stage_receipt.get('complete_literal_layout',len(A)==20416 and s['exterior_grade']==17)
    assert complete or prefix
    rhs=[(0,0)]*len(mr)+[(int(x)*F['denominator'],int(y)*F['denominator']) for x,y in R]
    rows=s['independent_rows']; cols=s['pivot_columns']
    W=gaussian_solve([[(A[j,k],B[j,k]) for k in cols] for j in rows],[rhs[j] for j in rows])
    n=lcm(*(z.denominator for x in W for z in x))
    ar=np.zeros(A.shape[1],dtype=object); ai=ar.copy()
    for j,(a,b) in zip(cols,W,strict=True):ar[j]=int(a*n);ai[j]=int(b*n)
    er=A@ar-B@ai-n*np.array([x for x,_ in rhs],dtype=object)
    ei=A@ai+B@ar-n*np.array([y for _,y in rhs],dtype=object)
    failure=np.flatnonzero((er!=0)|(ei!=0))
    put(out/'spinor-exact-witness.json',dict(rows=len(A),A3_rows=len(rr),metric_rows=len(mr),
        source_columns=A.shape[1],all_residuals_zero=not len(failure),failing_rows=failure.tolist(),
        complete_literal_layout=complete,lowest_tested_PBW_grade=s['exterior_grade'],
        source_coefficients=[[j,str(a),str(b)] for j,(a,b) in zip(cols,W,strict=True) if a or b],
        common_witness_denominator=n,input_sha256={f:sh(out/f) for f in
        ('exact-bands-device.json','spinor-band-rank.json','metric-gauge.npz','operands.npz')}))
    print('literal rows',len(A),'nonzero exact residuals',len(failure),flush=True)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    b=a.add_subparsers(dest='action',required=True)
    for action,paths in (('stage',('root','anchor','prior','out')),('gpu',('prior','out')),
                         ('rank',('out','leading')),('gpu_exact',('prior','out')),
                         ('exact_witness',('out',)),('rank_spinor',('out',)),
                         ('exact_spinor',('out',)),('spinor_witness',('out',)),('field_witness',('out',))):
        x=b.add_parser(action)
        for k in paths:x.add_argument(k,type=Path)
        if action=='stage':
            x.add_argument('--test-source',type=Path)
            x.add_argument('--field-source',type=int)
            x.add_argument('--literal-pivots',type=Path)
            x.add_argument('--allow-zero-rhs',action='store_true')
            for k in ('a','metric'):
                x.add_argument('--minimum-'+k,type=int,choices=range(14,33),default=14)
        if action=='spinor_witness':x.add_argument('--prefix',action='store_true')
        if action=='gpu':
            x.add_argument('--prime',type=int,default=257)
            x.add_argument('--imag-sign',type=int,choices=(-1,1),default=1)
            x.add_argument('--gpu-metric-rows',action='store_true')
            x.add_argument('--raw-field-output',action='store_true')
    v=vars(a.parse_args())
    globals()[v.pop('action')](**v)
