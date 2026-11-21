#!/usr/bin/env python3
"""Weight-restricted CUDA contraction for A28, D29, and the metric charts."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import torch

from run_frozen_Maxwell_degree31_gpu import Device, sh
from frozen_Maxwell_signed_limbs import reduce_signed


def cartan_operator(D,mat,rank,weights):
    # The raw form-major operator has axes (form_out,S_out,form_in,rawD).
    n=330 if rank==4 else 11
    SI=D.g(weights['SI'],int(weights['SI_div']))
    V3=D.g(weights['V3'],int(weights['V3_div']))
    k='V4I' if rank==4 else 'VI'
    V=D.g(weights[k],int(weights[k+'_div']))
    x=D.center(D.dot(mat.reshape(-1,32),SI.T.contiguous(),32*D.m**2))
    x=x.reshape(n,32,165,32).permute(2,0,1,3).contiguous()
    x=D.center(D.dot(V3.T.contiguous(),x.reshape(165,-1),165*D.m**2))
    x=x.reshape(165,n,32,32).permute(2,1,0,3).contiguous()
    x=D.center(D.dot(SI,x.reshape(32,-1),32*D.m**2))
    x=x.reshape(32,n,165,32).permute(1,0,2,3).contiguous()
    x=D.center(D.dot(V,x.reshape(n,-1),n*D.m**2))
    return D.scalar(x.reshape(n*32,165*32))


def phase_table(D):
    p=D.p
    t=[0]+[pow(4096*D.i,k,p) for k in range(4)]
    return D.data(np.array([-a for a in reversed(t[1:])]+t,dtype=np.int32))


def gpu_a(D,C,X,packet,root,wanted=None):
    offsets=np.fromfile(root/'A3-route-offsets.u64',dtype='<u8')
    raw=np.memmap(root/'A3-routes.bin',dtype='<i4',mode='r',shape=(int(offsets[-1]),3))
    F=X.shape[1]
    A=torch.zeros((len(packet['A3_rows']),F),device='cuda',dtype=D.word_dtype)
    forms=D.data(packet['A3_by_word'].astype(np.int64))
    ok=D.data(packet['A3_by_word_valid'])
    phases=phase_table(D)
    t=512
    lens=[]
    group=[]
    for j,(a,b) in enumerate(zip(offsets[:-1],offsets[1:],strict=True)):
        if wanted is not None and j not in wanted:
            continue
        for k in range(int(a),int(b),t):
            lens.append((k,min(k+t,int(b))))
            group.append(j)
    batch=64 if D.wide else 128
    for lo in range(0,len(lens),batch):
        lens1=lens[lo:lo+batch]
        ds=np.zeros((len(lens1),t,3),dtype=np.int32)
        for j,(k,l) in enumerate(lens1):
            ds[j,:l-k]=raw[k:l]
        r=D.data(ds)
        pos=D.data(np.asarray(group[lo:lo+batch],dtype=np.int64))
        field=forms[pos]
        mask=ok[pos]
        op=C[field[...,0,None],r[:,None,:,0].long()]
        y=D.center(X[r[...,1].long()].to(D.word_dtype)*phases[4+r[...,2].long(),None])
        z=D.center(D.dot(op,y,t*D.m**2,batch=True)).to(D.word_dtype)
        A.index_add_(0,field[...,1][mask],z[mask])
    D.mark('weighted_A28')
    return D.center(A)


def gpu_d(D,op,A,packet,tag,bank='DA_inputs'):
    link=D.data(packet[bank].astype(np.int64))
    link_ok=D.data(packet[bank+'_valid'])
    R=D.data(packet[tag+'_by_word'].astype(np.int64))
    good=D.data(packet[tag+'_by_word_valid'])
    Y=torch.zeros((int(packet[tag+'_row_count']),A.shape[1]),device='cuda',dtype=D.word_dtype)
    t=512
    ph=phase_table(D)
    for k in range(0,len(link),128):
        u=link[k:k+128]
        out=R[k:k+128]
        valid=good[k:k+128]
        if not bool(torch.any(valid)): continue
        summed=torch.zeros((len(u),out.shape[1],A.shape[1]),device='cuda',dtype=D.word_dtype)
        for j in range(0,u.shape[1],t):
            v=u[:,j:j+t]
            sel=out[...,0,None]
            a=op[sel,v[:,None,:,0]]
            b=D.center(A[v[...,1]].to(D.word_dtype)*ph[4+v[...,2],None])
            q=D.center(D.dot(a,b,t*D.m**2,batch=True))
            summed+=q.to(D.word_dtype)
        Y[out[...,1][valid]]=D.center(summed)[valid]
    D.mark(tag)
    return Y


def gpu_maxwell(D,A,packet,tag):
    a=D.data(packet[tag+'_edges'].astype(np.int64))
    y=torch.zeros((int(packet[tag+'_row_count']),A.shape[1]),device='cuda',dtype=D.word_dtype)
    if len(a):
        v=(a[:,2]+D.i*a[:,3])%D.p
        y.index_add_(0,a[:,0],D.center(v[:,None]*A[a[:,1]]).to(D.word_dtype))
    return D.center(y)


def gpu_metric(D,X,root,cached=None,all_sectors=False):
    T=np.load(root/'metric-gauge.npz') if cached is None else cached
    r=T['real']
    i=T['imag']
    if D.wide:
        r,i=r%D.p,i%D.p
    c=((r+D.i*i+D.m)%D.p-D.m).astype(np.float64 if D.wide else np.float32)
    ptr=T['offsets']
    lens=np.diff(ptr)
    bound=int(lens.max(initial=0))*D.m**2
    D.max_dot_bound=max(D.max_dot_bound,bound)
    assert bound+(D.m if D.wide else 0)<D.dot_limit
    a=torch.sparse_csr_tensor(D.data(ptr),D.data(T['indices'].astype(np.int64)),D.data(c),device='cuda',
                              size=(len(ptr)-1,len(X)))
    y=torch.sparse.mm(a,X.double() if D.wide else X.float())
    e=T['sector_ends']
    D.mark('metric_charts')
    if all_sectors:
        assert len(e)>0 and int(e[-1])==len(y)
        return tuple(D.center(y[int(a):int(b)]) for a,b in zip(np.r_[0,e[:-1]],e,strict=True))
    if len(e)==1:
        return D.center(y[:e[0]]),D.center(y[e[0]:])
    return D.center(y[:e[0]]),D.center(y[e[0]:e[1]])


def all_arrays(path):
    with np.load(path) as a:
        return {k:a[k] for k in a.files}


def needed_A3_words(src,select):
    """Collect literal A3 fan-in for every selected field row."""
    tags={'D29':'DA_inputs','E29':'DA_inputs'}
    tags.update({str(t):'DA'+str(t)[1:]+'_inputs'
                 for k in ('tail_D_tags','tail_E_tags')
                 for t in src.get(k,())})
    rows=set(range(len(src['A3_rows']))) if select.get('A3',[]) is None else set(select.get('A3',[]))
    for k,v in select.items():
        if k in tags:
            a=src[k+'_by_word']
            b=src[k+'_by_word_valid']
            chosen=b if v is None else (b&np.isin(a[...,1],v))
            take=chosen.any(axis=1)
            w=src[tags[k]][take]
            m=src[tags[k]+'_valid'][take]
            rows.update(map(int,w[...,1][m]))
        elif k.startswith('Maxwell_E'):
            a=src[k+'_edges']
            rows.update(map(int,a[:,1] if v is None else a[np.isin(a[:,0],v),1]))
    if len(rows)==len(src['A3_rows']):
        return None
    q=src['A3_by_word']; ok=src['A3_by_word_valid']
    return set(map(int,np.flatnonzero((np.isin(q[...,1],list(rows))&ok).any(axis=1))))


def run(prior,bank,root,weights,out,P,i,control,select=None,cache=None):
    D=Device(P,i);D.mark('initial')
    G,s,src=cache if cache is not None else (
        all_arrays(weights),all_arrays(prior/'stage.npz'),all_arrays(root/'weighted-packet.npz'))
    wanted=needed_A3_words(src,select) if select is not None and not control else None
    X=D.center(D.data(reduce_signed(src,P))).half()
    C,I=D.matrix(prior,s,bank)
    v=D.g(G['V3I'],int(G['V3I_div']))
    Cart=torch.empty(C.shape,device='cuda',dtype=torch.float16)
    for j in range(0,C.shape[1],4096):
        w=C[:,j:j+4096].contiguous()
        Cart[:,j:j+4096]=D.center(D.dot(v,w,165*D.m**2))
    A=gpu_a(D,Cart,X,src,root,wanted)
    del Cart
    if control:
        assert X.shape[1]==71
        K=D.route(s,C)
        q=D.center(D.dot(v,K.permute(1,0,2).reshape(165,-1),165*D.m**2))
        q=q.reshape(165,len(K),71).transpose(0,1)
        F=(1<<32)-1
        from itertools import combinations
        words=[F]+[F^(1<<i)^(1<<j) for i,j in combinations(range(32),2)]
        ids={m:k for k,m in enumerate(words)}
        rows=[(j,ids[int(u)],int(w)) for j,(u,w) in enumerate(src['A3_rows']) if int(u) in ids]
        a,b,c=np.asarray(rows).T
        assert torch.equal(A[D.data(a)].int(),q[D.data(b),D.data(c)].int())
        del K,q
    del C
    Q=np.load(prior/'raw-DA3-primitive-curl.npz')
    base=np.zeros((10560,5280),dtype=np.int16)
    srcids=np.repeat(np.arange(5280),np.diff(Q['offsets'].astype(np.int64)))
    base[Q['rows'],srcids]=((Q['real']+i*Q['imag']+D.m)%P-D.m).astype(np.int16)
    Xi=cartan_operator(D,D.data(base),4,G)
    T=np.load(prior/'Euler-banks.npz')
    R=cartan_operator(D,D.g(T['Rarita']),1,G)
    D.mark('weighted_descendant_banks')
    d=gpu_d(D,Xi,A,src,'D29')
    r=gpu_d(D,R,A,src,'E29')
    metric_names=[str(x) for x in src.get('metric_labels',('Metric26','Metric24'))]
    if 'metric_labels' in src:
        metric_outputs=gpu_metric(D,X,root,all_sectors=True)
    else:
        metric_outputs=gpu_metric(D,X,root)
    tail={}
    if 'tail_D_tags' in src:
        for k in src['tail_D_tags']:
            if select is None or k in select:
                tail[k]=gpu_d(D,Xi,A,src,k,'DA'+k[1:]+'_inputs')
        for k in src['tail_E_tags']:
            if select is None or k in select:
                tail[k]=gpu_d(D,R,A,src,k,'DA'+k[1:]+'_inputs')
        for k in src['tail_Maxwell_tags']:
            if select is None or k in select:
                tail[k]=gpu_maxwell(D,A,src,k)
        D.mark('complete_lower_tail')
    out.mkdir(parents=True,exist_ok=True)
    z=out/'rows.npz'
    fields=dict(A3=A,D29=d,E29=r,**dict(zip(metric_names,metric_outputs,strict=True)),**tail)
    if select is not None:
        assert set(select)<=set(fields)
        fields={k:(fields[k] if inds is None else fields[k][D.data(np.asarray(inds,dtype=np.int64))])
                for k,inds in select.items()}
    np.savez_compressed(z,**{str(k):y.to(torch.int16).cpu().numpy() for k,y in fields.items()})
    e={k:t-D.events['initial'] for k,t in D.events.items()}
    (out/'device.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-weighted-third-cuda-v1',prime=P,i_residue=i,
        packet_sha256=sh(root/'packet.json'),weighted_sha256=sh(weights),residue_sha256=sh(z),
        columns=int(X.shape[1]),upper_rows_matched_unpruned_control=control,
        max_dot_bound=D.max_dot_bound,timing=e),indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('prior','bank','packet','weights','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--prime',type=int,default=257)
    p.add_argument('--i',type=int,default=16)
    p.add_argument('--control',action='store_true')
    p.add_argument('--capacity',type=Path)
    p.add_argument('--row-export',type=Path)
    a=p.parse_args()
    r=None if a.row_export is None else json.loads(a.row_export.read_text())
    if a.capacity is None:
        run(a.prior,a.bank,a.packet,a.weights,a.out,a.prime,a.i,a.control,r)
    else:
        B=json.loads(a.capacity.read_text())
        assert B['input_sha256']==dict(packet=sh(a.packet/'packet.json'),weights=sh(a.weights))
        cache=tuple(map(all_arrays,(a.weights,a.prior/'stage.npz',a.packet/'weighted-packet.npz')))
        for pp in B['primes']:
            i=next(i for i in range(1,(pp+1)//2) if i*i%pp==pp-1)
            for s,q in (('plus',i),('minus',pp-i)):
                run(a.prior,a.bank,a.packet,a.weights,a.out/f'{pp}-{s}',pp,q,a.control,r,cache)
