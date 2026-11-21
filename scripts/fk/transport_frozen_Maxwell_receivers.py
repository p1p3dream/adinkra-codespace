#!/usr/bin/env python3
"""Apply the exact open-pair donor words to the 53 receiving intertwiners."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from hashlib import sha256
import json
from math import gcd, lcm, prod
from pathlib import Path

import numpy as np

from count_frozen_Maxwell_top_packet import ZERO, plus
from stage_frozen_Maxwell_next_recoupled import exterior_index, mask_actions, source_slots
from stage_frozen_Maxwell_top_intertwiners import action_basis
from frozen_Maxwell_signed_limbs import decode_signed,encode_signed


def digest(f):
    h=sha256()
    with f.open('rb') as io:
        while data:=io.read(1<<20):
            h.update(data)
    return h.hexdigest()


def run(fixture,replay,output,wide_lib=None):
    if wide_lib is not None:
        from frozen_Maxwell_wide_transport import Wide
        native=Wide(wide_lib)
    else:
        native=None
    cat=replay/'catalogue.json'
    td=replay/'donor-transfer.json'
    D=json.loads(td.read_text())
    assert D['input_sha256']['catalogue']==digest(cat)
    assert D['input_sha256']['Clifford']==digest(fixture)
    K=json.loads(cat.read_text())
    power=K.get('momentum_polynomial_degree',2)
    sw,_,hw,roots,*_=action_basis(json.loads(fixture.read_text()),lowering=True)
    expected=tuple(D['target_weight'])
    terms=defaultdict(dict)
    for t,w,r,s in D['exact_donor_terms']:
        terms[t][tuple(w)]=Q(r,s)
    output.mkdir(parents=True,exist_ok=True)
    entries=[]
    for field,miss,carrier_weight in (('H',2*power+1,hw),('scale',2*power,(ZERO,))):
        ex=exterior_index(sw,miss)
        for lab,W in enumerate(K['types']):
            name=f'{field}{lab}'
            d=replay/name
            if not d.exists():
                continue
            stage=d/'stage.json'
            kernel=d/'exact-kernel.json'
            h=digest(stage)
            a=json.loads(stage.read_text())['cases'][name]
            k=json.loads(kernel.read_text())
            assert k['raw_stage_sha256']==h
            k=k['cases'][name]
            if 'compact_kernel_file' in k:
                f=d/k['compact_kernel_file']
                assert digest(f)==k['compact_kernel_sha256']
                obj=np.load(f)
                D0=obj['indptr']
                zz=obj['indices']; ww=decode_signed(obj)
                f=d/a['compact_file']
                assert digest(f)==a['compact_file_sha256']
                src_coords=np.load(f)['coordinate_basis']
                ncols=len(D0)-1
                def kvs():
                    for i,j in zip(D0,D0[1:]):
                        yield zip(zz[i:j].tolist(),ww[i:j].tolist(),[1]*int(j-i),strict=True)
                hvs=lambda: (list(c) for c in kvs())
            else:
                src_coords=np.array(a['coordinate_basis'],dtype=np.uint32)
                h0=k['kernel_basis']
                ncols=len(h0)
                hvs=lambda: iter(h0)
            wt=tuple(W['type_weight'])

            @lru_cache(None)
            def coordinates(w):
                return list(source_slots(ex,carrier_weight,w))

            @lru_cache(None)
            def addresses(w):
                return {k:i for i,k in enumerate(coordinates(w))}

            degrees=[]
            sparse_roots=[]
            for delta,rs,_,rh in roots:
                deg=gcd(*(c for x in rs for c in x.values()),
                        *(c for x in (rh if field=='H' else []) for c in x.values()))
                sparse_roots.append((delta,
                    [{k:v//deg for k,v in x.items()} for x in rs],
                    [{k:v//deg for k,v in x.items()} for x in rh]))
                degrees.append(deg)

            @lru_cache(None)
            def exterior_action(j,m):
                return tuple(mask_actions(m,sparse_roots[j][1]))

            @lru_cache(maxsize=64)
            def transition(w,j):
                delta,_,rh=sparse_roots[j]
                dest=plus(w,delta)
                ix=addresses(dest)
                x,y,c=[],[],[]
                for u,(m,i,z) in enumerate(coordinates(w)):
                    assert z==0
                    for mask,coeff in exterior_action(j,m):
                        x.append(u); y.append(ix[mask,i,z]); c.append(coeff)
                    if field=='H':
                        for label,coeff in rh[i].items():
                            x.append(u); y.append(ix[m,label,z]); c.append(coeff)
                x,y,c=(np.array(z,dtype=np.int32) for z in (x,y,c))
                norm=np.bincount(y,weights=np.abs(c),minlength=len(ix))
                return dest,x,y,c,int(norm.max(initial=0))

            wide=int(k.get('largest_kernel_coefficient',0))>=2**63
            inputs=np.zeros((len(coordinates(wt)),ncols),dtype=object if wide else np.int64)
            scalars=[]
            assert np.array_equal(src_coords,np.asarray(coordinates(wt),dtype=np.uint32))
            for j,x in enumerate(hvs()):
                f=lcm(*(s for _,r,s in x))
                scalars.append(f)
                for key,r,s in x:
                    inputs[key,j]=r*(f//s)
            mon={
                w:c*prod(degrees[j] for j in w) for w,c in terms[lab].items()
            }
            denom=lcm(*(x.denominator for x in mon.values()))
            comb={w:int(x*denom) for w,x in mon.items()}
            result=np.zeros((len(coordinates(expected)),ncols),dtype=np.int64)
            acc=0
            max_bound=0
            touched=0

            def walk(wt,words,invec):
                nonlocal acc,max_bound,touched,result
                if () in words:
                    assert wt==expected
                    q=words[()]
                    inc=abs(q)*int(np.abs(invec).max(initial=0))
                    acc+=inc
                    if acc>=2**62 and result.dtype!=object:
                        result=result.astype(object)
                    result[:]+=q*invec
                    touched+=1
                for j in range(5):
                    sub={w[1:]:v for w,v in words.items() if w and w[0]==j}
                    if not sub:
                        continue
                    w,x,y,c,norm=transition(wt,j)
                    bound=norm*int(np.abs(invec).max(initial=0))
                    max_bound=max(max_bound,bound)
                    if bound>=2**62 and invec.dtype!=object:
                        invec=invec.astype(object)
                    out=np.zeros((len(coordinates(w)),ncols),dtype=invec.dtype)
                    np.add.at(out,y,c[:,None]*invec[x])
                    walk(w,sub,out)

            if native is not None:
                R=np.zeros((len(result),ncols,2),dtype=np.uint64)
                def walk_native(wt,words,invec):
                    nonlocal acc,max_bound,touched
                    if () in words:
                        assert wt==expected
                        acc=native.accumulate(R,invec,words[()],acc)
                        touched+=1
                    for j in range(5):
                        sub={w[1:]:v for w,v in words.items() if w and w[0]==j}
                        if sub:
                            w,x,y,c,norm=transition(wt,j)
                            q,bound=native.apply(invec,len(coordinates(w)),x,y,c,norm)
                            max_bound=max(max_bound,bound)
                            walk_native(w,sub,q)
                walk_native(wt,comb,native.pack(inputs))
                primitive=native.primitive(R) if power>2 else []
                save=native.array(R)
                live=int(np.count_nonzero(np.any(R!=0,axis=2)))
            else:
                walk(wt,comb,inputs)
                assert all(np.any(result,axis=0))
                primitive=[]
                if power>2:
                    for j,x in enumerate(result.T):
                        v=gcd(*(int(z) for z in x if z))
                        result[:,j]=x//v
                        primitive.append(str(v))
                save=encode_signed(result.flat,result.shape) if result.dtype==object else dict(values=result)
                live=int((result!=0).sum())
            assert touched==len(comb)
            scales_original=[int(d*denom) for d in scalars]
            f=output/(name+'.npz')
            np.savez_compressed(f,coordinates=np.array(coordinates(expected),dtype=np.uint64),**save)
            entries.append(dict(slot=name,source_stage_sha256=h,source_kernel_sha256=digest(kernel),
                                normalized_rows=len(result),columns=ncols,
                                terms_in_common_donor_evaluation=touched,
                                input_divisors=[str(v) for v in scales_original],
                                primitive_receiver_divisors=primitive,
                                coefficient_capacity_bound=max(acc,max_bound),
                                received_sha256=digest(f)))
            print(name,result.shape,live,max(acc,max_bound),flush=True)
            transition.cache_clear()
            coordinates.cache_clear()
            addresses.cache_clear()
            exterior_action.cache_clear()
    assert sum(r['columns'] for r in entries)==K['total_lower_maps']
    (output/'received.json').write_text(json.dumps(dict(
        schema='11d-frozen-Maxwell-exact-lower-source-open-pair-v1',
        donor_transfer_sha256=digest(td),catalogue_sha256=digest(cat),target_weight=expected,
        momentum_polynomial_degree=power,
        native_signed_128=wide_lib is not None,
        cases=entries,
        scope='Exact integer copies of the lower source intertwiners at the open pair. Recorded constants specify the column rescalings.'),
        indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for a in ('fixture','replay','output'):
        p.add_argument(a,type=Path)
    p.add_argument('--wide-library',type=Path)
    a=p.parse_args()
    run(a.fixture,a.replay,a.output,a.wide_library)
