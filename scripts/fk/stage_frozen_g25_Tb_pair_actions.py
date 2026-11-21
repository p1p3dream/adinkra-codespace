#!/usr/bin/env python3
"""Combine both XOR source classes in the actual Clifford action on a Fock code."""
import argparse
from ctypes import CDLL,c_void_p,c_long,c_ulong
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from run_g27_cartan_stonkbot import publish
from solve_descendant_reduced_null_module import derivative


def packed_hash(M):
    return hashlib.sha256(memoryview(M)).hexdigest()


def wait_for_basis(receipt,path,t1,t2,deadline):
    while True:
        if receipt.exists():
            R=json.loads(receipt.read_bytes())
            T={x['xor']:x for x in R['blocks']}
            if t1 in T and t2 in T:
                mats=[]
                for t in (t1,t2):
                    A=np.load(path/f'formal-image-{t}.npy')
                    assert packed_hash(A)==T[t]['basis_sha256']
                    mats.append(A)
                return mats,T
        if time.monotonic()>deadline:raise TimeoutError((t1,t2))
        time.sleep(1)


def phases(f,p,i):
    vals=[]
    for d in range(16):
        s,(z,k)=derivative(d,f^(1<<(d//2)))
        assert s==f
        vals.append((z+k*i)%p)
    assert all(vals)
    return vals


def rank_projection(A,B,param,p,null):
    x,y=A.shape
    assert A.shape==B.shape
    info=np.ascontiguousarray(A,dtype=np.int32)
    Z=np.empty((x-y,x),dtype=np.uint64)
    got=null(info.ctypes.data,x,y,p,Z.ctypes.data,len(Z))
    assert got==len(Z)
    assert not ((Z.astype(np.int64)@info)%p).any()
    assert np.all(np.count_nonzero(Z[:,(np.count_nonzero(Z,axis=0)==1)]==1,axis=1)>0)
    X=[]
    zero=phases(0,p,16)
    for mode,dids in enumerate(param):
        rows=np.asarray([k for k,d in enumerate(dids) if d>=0],dtype=np.int64)
        d=np.asarray([dids[k] for k in rows],dtype=np.int64)
        assert len(rows) and all(t//2==mode for t in d)
        ratio=np.asarray([zero[t^1]*pow(zero[t],-1,p)%p for t in d],dtype=np.int64)
        V=(Z[:,rows].astype(np.int64)*ratio)%p
        # Every intermediate in an IEEE double dot product is a
        # nonnegative integer bounded by len(rows)*(p-1)^2.
        assert len(rows)*(p-1)**2<2**53
        W=V.astype(np.float64)@B[rows].astype(np.float64)
        X.append(W.astype(np.int64)%p)
    return np.asarray(X),packed_hash(Z)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ('formal','basis_receipt','bases','flint','stage','output'):
        ap.add_argument(k,type=Path)
    ap.add_argument('--pairs',type=int,default=8)
    a=ap.parse_args()
    meta=json.loads(a.formal.read_bytes())
    p=meta['prime']; assert p==257
    num={x['xor']:x['lifted_modular_defect'] for x in meta['literal_high_frame']}
    assert len(num)==16 and sum(num.values())==2320
    code=[sum((c^((j&k).bit_count()&1))<<j for j in range(8)) for k in range(8) for c in (0,1)]
    F=sorted(code+[x^1 for x in code])
    assert len({f^(1<<j) for f in F for j in range(8)})==len(F)*8==256
    off=meta['tag_offset']
    def lex(t):
        return [(d//2,t^d^off,l,d) for d in range(16) for l in range(num[t^d^off])]
    N=CDLL(str(a.flint)).frozen_socle_left_nullspace
    N.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long];N.restype=c_long
    records=[]
    a.stage.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    for t in range(0,2*a.pairs,2):
        (A,B),status=wait_for_basis(a.basis_receipt,a.bases,t,t^1,start+1200)
        k=lex(t); k2={r[:3]:(j,r[3]) for j,r in enumerate(lex(t^1))}
        assert len(k)==len(k2)==2320
        idx=[]
        for akey in k:
            j,v=k2[akey[:3]]
            assert v==akey[3]^1
            idx.append(j)
        modes=[[r[3] if r[0]==i else -1 for r in k] for i in range(8)]
        P,Zsha=rank_projection(A,B[idx],modes,p,N)
        assert P.shape==(8,836,1484)
        for f in F:
            sig=np.asarray([1-2*((f>>m)&1) for m in range(8)],dtype=np.int64)
            M=np.ascontiguousarray(np.sum(P*sig[:,None,None],axis=0)%p,dtype='<u2')
            v=phases(f,p,16)
            z=phases(0,p,16)
            for row in k:
                mode,_,_,d=row
                rat=v[d^1]*pow(v[d],-1,p)%p
                assert rat==int(sig[mode])*z[d^1]*pow(z[d],-1,p)%p
            key=(25,t,f,2)
            np.save(a.stage/('w-'+'_'.join(map(str,key))+'.npy'),M,allow_pickle=False)
            records.append({'doubled_weight':key,'orbit':1,'projection_rows':M.shape[0],
                      'source_columns':M.shape[1],'target_rows':M.shape[0],
                      'rank_lower_bound':None,'residue_dtype':'uint16','residue_matrix_sha256':packed_hash(M),
                      'source_xor_pair':[t,t^1],'code_fock':f,'base_rank':A.shape[1],'phase_signs':sig.tolist(),
                      'cokernel_basis_sha256':Zsha,
                      'formal_bases_sha256':[status[u]['basis_sha256'] for u in (t,t^1)]})
        publish(a.output,{'schema':'11d-frozen-grade25-coded-paired-Fock-projectors-v1','prime':p,
                         'inputs':{'formal':hashlib.sha256(a.formal.read_bytes()).hexdigest()},
                         'disjoint_code_fock_inputs':F,'blocks':records})
        print(t,32,M.shape,flush=True)


if __name__=='__main__':
    main()
