#!/usr/bin/env python3
"""Stage the sparse Cartan packet for the third-band Maxwell replay."""

import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from evaluate_frozen_Maxwell_top_metric import FULL, SYM, SYM_ID, bit_labels, seal_inputs, wedge_sign
from solve_frozen_Maxwell_global_metric_bands import exact_metric_setup
from transport_frozen_Maxwell_receivers import digest
from frozen_Maxwell_signed_limbs import write_signed_block


def buckets(rows):
    b=defaultdict(list)
    for j,(m,k) in enumerate(rows):
        b[int(m)].append((int(k),j))
    return b


def arrow_buckets(A,req,B):
    b=buckets(A)
    ww=[]
    for m in req:
        r=[]
        for d in range(32):
            if m>>d&1:
                t=m^(1<<d)
                for f,j in b.get(t,()):
                    r.append((f*32+d,j,wedge_sign(d,t)))
            for k in np.flatnonzero(B[d]):
                k=int(k)
                if m>>k&1:
                    continue
                t=m|(1<<k)
                z=int(B[d,k])
                assert z in (-4096,4096)
                for f,j in b.get(t,()):
                    r.append((f*32+d,j,2*(z//4096)*wedge_sign(k,t)))
        ww.append(r)
    return ww


def rectang(groups,n,with_index=False):
    depth=max(map(len,groups),default=0)
    a=np.zeros((len(groups),depth,n),dtype=np.int32)
    ok=np.zeros(a.shape[:-1],dtype=bool)
    for j,v in enumerate(groups):
        if len(v):
            a[j,:len(v)]=v
            ok[j,:len(v)]=True
    return a,ok


def stage_tail(W,a,B,prior):
    # Form the raw Maxwell Euler bank in the same Cartan frame. This avoids
    # a special assumption about the sign of the isotropic null pair.
    E=np.load(prior/'Euler-banks.npz')['Maxwell']
    def numbers(key):
        n=W[key]
        return (n[...,0]+1j*n[...,1])/int(W[key+'_div'])
    X=numbers('V3I')@(E[...,0]+1j*E[...,1])@numbers('V3')
    assert np.array_equal(X.real,X.real.round()) and np.array_equal(X.imag,X.imag.round())
    assert np.count_nonzero(X)>0 and np.abs(X).max()==2
    ix={tuple(map(int,k)):j for j,k in enumerate(a)}
    rows={}
    tagD=[];tagE=[];tagM=[]
    for degree in range(27,0,-2):
        if f'D{degree}' not in W:
            continue
        d,r=W[f'D{degree}'],W[f'Rarita_E{degree}']
        db,rb=buckets(d),buckets(r)
        joint=sorted(set(db)|set(rb))
        links,links_ok=rectang(arrow_buckets(a,joint,B),3)
        n0,n1=f'D{degree}',f'E{degree}'
        rows[f'DA{degree}_inputs']=links
        rows[f'DA{degree}_inputs_valid']=links_ok
        rows[n0+'_by_word'],rows[n0+'_by_word_valid']=rectang([db[w] for w in joint],2)
        rows[n1+'_by_word'],rows[n1+'_by_word_valid']=rectang([rb[w] for w in joint],2)
        rows[n0+'_row_count']=np.array(len(d))
        rows[n1+'_row_count']=np.array(len(r))
        tagD.append(n0);tagE.append(n1)
    for degree in range(26,0,-2):
        name=f'Maxwell_E{degree}'
        if name not in W:
            continue
        a0=W[name]
        t=[]
        for j,(word,o) in enumerate(a0):
            for f in np.flatnonzero(X[o]):
                x=ix.get((int(word),int(f)))
                if x is not None:
                    r=X[o,f]
                    t.append((j,x,int(r.real),int(r.imag)))
        rows[name+'_edges']=np.array(t,dtype=np.int32).reshape(-1,4)
        rows[name+'_row_count']=np.array(len(a0))
        tagM.append(name)
    rows['tail_D_tags']=np.array(tagD)
    rows['tail_E_tags']=np.array(tagE)
    rows['tail_Maxwell_tags']=np.array(tagM)
    return rows


def source_merge(upper,third):
    keys=upper['source_keys'].astype(np.uint32)
    x=upper['X'].astype(np.int64)
    if third is None:
        return keys,dict(values=x),x.shape,{}
    r=json.loads((third/'received.json').read_text())
    n=r['cases']
    h=[];scale=[]
    for c in n:
        f=third/(c['slot']+'.npz')
        assert digest(f)==c['received_sha256']
        d=np.load(f)
        q=d['coordinates'].astype(np.uint32)
        pick='signed_limbs' if 'signed_limbs' in d else 'values'
        elem=(c,q,{pick:d[pick]})
        d.close()
        (h if c['slot'].startswith('H') else scale).append(elem)
    dest=np.concatenate((keys,h[0][1].copy(),scale[0][1].copy()))
    dest[-len(scale[0][1]):,2]=1
    n0,n1=len(keys),len(h[0][1])
    shape=(len(dest),176)
    width=max((y['signed_limbs'].shape[-1] for _,_,y in h+scale if 'signed_limbs' in y),default=0)
    if width:
        xm=np.zeros(shape+(max(width,2),),dtype=np.uint32)
    else:
        xm=np.zeros(shape,dtype=np.int64)
    write_signed_block(xm[:n0,:71],dict(values=x))
    j=71
    order=[]
    for t,q,y in h+scale:
        target=n0 if t['slot'].startswith('H') else n0+n1
        assert np.array_equal(q[:,0:2],dest[target:target+len(q),:2])
        k=next(iter(y.values())).shape[1]
        write_signed_block(xm[target:target+len(q),j:j+k],y)
        j+=k
        order.append((t['slot'],k))
    assert j==176
    return dest,{'signed_limbs' if width else 'values':xm},shape,dict(
        third_received=digest(third/'received.json'),third_slot_order=order)


def metric_bank(results,old_stage,old_kernel,keys,W,out,labels=('Metric26','Metric24')):
    rootdata,data=seal_inputs(results,old_stage,old_kernel)
    return metric_bank_from_fixtures(data,keys,W,out,labels)


def metric_bank_from_fixtures(data,keys,W,out,labels):
    _,d0,A,B=exact_metric_setup(data)
    z=W['VI']
    V=z[...,0]+1j*z[...,1]
    vi=int(W['VI_div'])
    geo=W['metric_chart_fields']
    R=np.empty((66,55),dtype=np.complex128)
    for j,(a,b) in enumerate(SYM):
        R[j]=[V[i,a]*V[n,b]+(V[i,b]*V[n,a] if a!=b else 0) for i,n in geo]
    M=A@R
    C=((B[7]+1j*B[8])@M.reshape(32,-1)).reshape(32,320,55)
    S=np.array([2 if a==b==0 else -2 if a==b else 0 for a,b in SYM])@R
    S*=32*d0
    assert np.max(np.abs(C),initial=0)<2**40 and np.max(np.abs(M),initial=0)<2**40
    find={tuple(map(int,k)):i for i,k in enumerate(keys)}
    assert len(find)==len(keys)
    idx=[]; re=[]; im=[]; ptr=[0]
    opname=[]
    rb={}
    Wedge=[[(tuple((int(h),complex(2*M[d,h,k])) for h in np.flatnonzero(M[d,:,k])))
             for k in range(55)] for d in range(32)]
    Con=[[(tuple((int(h),complex(C[d,h,k])) for h in np.flatnonzero(C[d,:,k])))
           for k in range(55)] for d in range(32)]
    for label in labels:
        for m,k in W[label]:
            m,k=int(m),int(k)
            o=defaultdict(complex)
            def add(w,d,h,z):
                j=find.get((w,h,0))
                if j is not None:
                    o[j]+=z*wedge_sign(d,w)
            for d in bit_labels(m):
                w=m^(1<<d)
                for h,z in Wedge[d][k]:
                    add(w,d,h,z)
            for d in bit_labels(FULL^m):
                w=m|(1<<d)
                for h,z in Con[d][k]:
                    add(w,d,h,z)
            j=find.get((m,0,1))
            if j is not None:
                o[j]+=S[k]
            for j,z in sorted(o.items()):
                if z:
                    a,b=int(complex(z).real),int(complex(z).imag)
                    assert z==complex(a,b)
                    idx.append(j);re.append(a);im.append(b)
            ptr.append(len(idx))
        opname.append(len(ptr)-1)
    p=out/'metric-gauge.npz'
    np.savez_compressed(p,offsets=np.asarray(ptr,dtype=np.int64),indices=np.asarray(idx,dtype=np.int32),
                        real=np.asarray(re,dtype=np.int64),imag=np.asarray(im,dtype=np.int64),
                        sector_ends=np.array(opname,dtype=np.int64),denominator=32*d0*vi*vi)
    return dict(shape=[len(ptr)-1,len(keys)],nonzero=len(idx),common_denominator=32*d0*vi*vi)


def run(results,prior,weighted,old_stage,old_kernel,out,third=None,tail=False):
    m=np.load(weighted)
    p=np.load(prior/'stage.npz')
    keys,vals,shape,more=source_merge(p,third)
    B=p['B']
    assert not B[:,:,0].any()
    B=B[:,:,1]
    even=('A32','A30','A28','A26','A24','A22') if tail else ('A32','A30','A28')
    a=np.concatenate([m[k] for k in even if k in m])
    groups=buckets(a)
    words=list(groups)
    aa,am=rectang(list(groups.values()),2)
    d,r=m['D29'],m['Rarita_E29']
    dd,rr=buckets(d),buckets(r)
    joint=sorted(set(dd)|set(rr))
    DL,DM=rectang(arrow_buckets(a,joint,B),3)
    DS,DSm=rectang([dd[w] for w in joint],2)
    RS,RSm=rectang([rr[w] for w in joint],2)
    out.mkdir(parents=True,exist_ok=True)
    keys.astype('<u4').tofile(out/'source-keys.u32')
    np.asarray(words,dtype='<u4').tofile(out/'A3-words.u32')
    B.astype('<i4').tofile(out/'B-imag.i32')
    lower=stage_tail(m,a,B,prior) if tail else {}
    np.savez_compressed(out/'weighted-packet.npz',**vals,A3_rows=a,
                        A3_by_word=aa,A3_by_word_valid=am,DA_inputs=DL,DA_inputs_valid=DM,
                        D29_by_word=DS,D29_by_word_valid=DSm,E29_by_word=RS,E29_by_word_valid=RSm,
                        input_count=shape[1],D29_row_count=len(d),E29_row_count=len(r),**lower)
    metric=metric_bank(results,old_stage,old_kernel,keys,m,out)
    result=dict(schema='11d-frozen-Maxwell-weighted-third-packet-v1',
                input_count=shape[1],source_table_shape=list(shape),A3_weighted_rows=len(a),
                derivative_weighted_rows=len(d),Rarita_Euler_weighted_rows=len(r),metric=metric,
                hashes={f:digest(out/f) for f in ('source-keys.u32','A3-words.u32','B-imag.i32',
                              'weighted-packet.npz','metric-gauge.npz')},
                input_sha256=dict(prior_stage=digest(prior/'manifest.json'),weighted=digest(weighted),**more))
    (out/'packet.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(result['source_table_shape'],len(a),len(d),len(r),metric,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('results','prior','weighted','old_stage','old_kernel','out'):
        p.add_argument(k,type=Path)
    p.add_argument('--third',type=Path)
    p.add_argument('--tail',action='store_true')
    a=p.parse_args()
    run(a.results,a.prior,a.weighted,a.old_stage,a.old_kernel,a.out,a.third,a.tail)
