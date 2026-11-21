#!/usr/bin/env python3
"""Gaussian CRT capacities for the weighted third-band source replay."""
import argparse
from hashlib import file_digest
from itertools import combinations
import json
from math import isqrt,prod
from pathlib import Path

import numpy as np

from bound_frozen_Maxwell_degree31_CRT import primes
from frozen_Maxwell_signed_limbs import decode_signed
def digest(path):
    with path.open('rb') as a:
        return file_digest(a,'sha256').hexdigest()


def l_one(M):
    return np.abs(M.astype(np.int64)).sum(axis=-1)


def run(prior,packet,weights,out,global_source_bound=None):
    c=json.loads((prior/'compile.json').read_text())
    x=np.load(prior/'stage.npz')
    W=np.load(weights)
    T=np.load(packet/'weighted-packet.npz')
    if global_source_bound is None:
        X=np.abs(decode_signed(T)).max(axis=1)
    else:
        X=None
        assert type(global_source_bound)==int and global_source_bound>0
    d=int(x['div'])
    inv=l_one(x['S_inv'])
    S=int(inv.max())
    H=int(l_one(x['H']).sum(axis=0).max())
    vi=l_one(W['V3I'])
    aform=int(vi.sum(axis=1).max())
    bag=[
        aform*4*c['cubic_max']*H*4960*6*S**3,
        aform*2*d*d*c['twice_linear_max']*H*32*S,
        aform*2*d*c['scaled_scalar_max']*496*2*S*S,
        aform*d**3*c['scaled_scalar_max'],
    ]
    O=np.fromfile(packet/'A3-route-offsets.u64',dtype='<u8')
    R=np.memmap(packet/'A3-routes.bin',dtype='<i4',mode='r',shape=(int(O[-1]),3))
    arows=T['A3_rows']
    words=T['A3_by_word']
    valid=T['A3_by_word_valid']
    res=[0]*len(arows)
    limit=np.array([320*4960,320*(4960+32),320*(4960+32)+496,320*(4960+32)+497])
    phase=np.array([0,1,4096,4096**2,4096**3],dtype=object)
    for j,(a,b) in enumerate(zip(O,O[1:])):
        r=R[int(a):int(b)]
        op,s,c=r.T
        typ=np.searchsorted(limit,op,side='right')
        ex=np.abs(c)
        if X is None:
            bins=np.bincount(5*typ+ex,minlength=20)
            M=global_source_bound*sum(bag[k]*int(phase[t])*int(bins[5*k+t])
                                     for k in range(4) for t in range(1,5))
        elif len(s)*int(X[s].max(initial=0))<2**53:
            w=X[s]
            bins=np.bincount(5*typ+ex,weights=w.astype(np.float64),minlength=20)
            M=sum(bag[k]*int(phase[t])*int(bins[5*k+t]) for k in range(4) for t in range(1,5))
        else:
            w=X[s]
            val=phase[ex]*w.astype(object)
            M=sum(bag[k]*int(val[typ==k].sum()) for k in range(4))
        q=words[j,valid[j]]
        for _,g in q:
            res[g]=M
    def da_bound(key):
        da,good=T[key],T[key+'_valid']
        return max((sum(res[int(j)]*int(phase[abs(c)]) for _,j,c in a[b])
                    for a,b in zip(da,good,strict=True)),default=0)
    dx=da_bound('DA_inputs')
    P=np.load(prior/'raw-DA3-primitive-curl.npz')
    pr=int(max(np.abs(P['real']).max(),np.abs(P['imag']).max()))*2
    E=np.load(prior/'Euler-banks.npz')
    er=int(l_one(E['Rarita']).max())
    B=int(inv.sum(axis=0).max())*int(inv.sum(axis=1).max())*int(l_one(W['V3']).sum(axis=0).max())
    denA=4*d**3*int(W['V3I_div'])
    denDA=denA*d*d*int(W['V3_div'])
    mat=np.load(packet/'metric-gauge.npz')
    absolute=(np.abs(mat['real'])+np.abs(mat['imag']))
    vv=absolute if X is None else absolute.astype(object)*X[mat['indices']]
    value=0
    off=mat['offsets']
    for a,b in zip(off,off[1:]):
        value=max(value,int(vv[a:b].sum()))
    if X is None:
        value*=global_source_bound
    bounds=dict(A3=max(res),D29=dx*B*pr*int(l_one(W['V4I']).sum(axis=1).max()),
                E29=dx*B*er*int(l_one(W['VI']).sum(axis=1).max()),Metric26=value,Metric24=value)
    dens=dict(A3=denA,D29=denDA*int(W['V4I_div']),E29=denDA*int(W['VI_div']),
              Metric26=1,Metric24=1)
    if 'metric_labels' in T:
        for tag in map(str,T['metric_labels']):
            assert tag.startswith('Metric')
            bounds[tag]=value;dens[tag]=1
    if 'tail_D_tags' in T:
        for n in ('27','25','23','21','19','17'):
            if 'DA'+n+'_inputs' not in T:
                continue
            p0=da_bound('DA'+n+'_inputs')
            for key,M,frame in (('D'+n,pr,'V4I'),('E'+n,er,'VI')):
                bounds[key]=p0*B*M*int(l_one(W[frame]).sum(axis=1).max())
                dens[key]=denDA*int(W[frame+'_div'])
        for tag in T['tail_Maxwell_tags']:
            edges=T[tag+'_edges']
            caps=[0]*int(T[tag+'_row_count'])
            for a,b,r,i in edges:
                caps[a]+=res[b]*(abs(int(r))+abs(int(i)))
            bounds[tag]=max(caps,default=0)
            dens[tag]=denA
    pp=[]
    extra=() if 'tail_D_tags' not in T else tuple(
        p for p in range(261,354,4) if all(p%d for d in range(2,isqrt(p)+1)))
    for p in tuple(primes())+extra:
        if any(z%p==0 for z in dens.values()):
            continue
        pp.append(p)
        if prod(pp)>2*max(bounds.values()):
            break
    assert prod(pp)>2*max(bounds.values()),(
        prod(pp).bit_length(),{k:int(v).bit_length() for k,v in bounds.items()})
    out.write_text(json.dumps(dict(schema='11d-Maxwell-weighted-third-band-CRT-capacity-v1',
        denominator=dens,absolute_numerator_bound={k:str(v) for k,v in bounds.items()},
        metric_already_integral_device_scale=int(mat['denominator']),
        bound_bits={k:v.bit_length() for k,v in bounds.items()},
        input_sha256=dict(packet=digest(packet/'packet.json'),weights=digest(weights)),
        source_absolute_global_bound=global_source_bound,
        primes=pp,prime_product=str(prod(pp))),indent=2,sort_keys=True)+'\n')
    print(bounds.keys(),[v.bit_length() for v in bounds.values()],pp,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('prior','packet','weights','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--global-source-bound',type=int)
    a=p.parse_args()
    run(a.prior,a.packet,a.weights,a.out,a.global_source_bound)
