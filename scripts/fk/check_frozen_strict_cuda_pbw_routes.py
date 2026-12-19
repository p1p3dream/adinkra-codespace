#!/usr/bin/env python3
"""Compare the CUDA sparse PBW transpose with the literal CPU oracle."""

from argparse import ArgumentParser
from ctypes import CDLL,c_int,c_void_p
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from time import perf_counter

import numpy as np

from apply_frozen_opposite_pair_fourform_rows import adjoint
from check_frozen_pair_fourform_canary import residues
from check_frozen_pair_metric_residual import FIELDS,METRIC_PIN,setup
from stage_frozen_universal_orthogonal_pair import GAMMA_PIN


def check(library,clifford,metric,rows):
    c,m,r=(q.read_bytes() for q in (clifford,metric,rows))
    assert sha256(c).hexdigest()==GAMMA_PIN and sha256(m).hexdigest()==METRIC_PIN
    B=setup(json.loads(c),json.loads(m))[3]/2
    words=sorted({x["PBW_Weyl_mask"] for sect in json.loads(r)["sections"].values()
                  for band in sect["bands"].values()
                  for packet in [band.get("rarita_full_vector_spinor")] if packet is not None
                  for x in packet["literal_separating_rows"]})
    assert len(words)>40 and max(words)==0xffffffff
    triples=list(combinations(range(32),3))
    focus=sorted({0,0xffffffff,0x55555555,0xaaaaaaaa,*words[::max(1,len(words)//6)]})
    rng=np.random.default_rng(7635219)
    N=4096
    ix=rng.integers(0,len(triples),N)
    test=[(w,j,-1,-1) for w in words for j in range(32)]
    test.extend((w,*t) for w in focus for t in triples)
    test.extend((int(w),*triples[i]) for w,i in zip(rng.integers(0,2**32,N),ix))
    inp=np.array(test,dtype="<i8").astype("<i4")
    lib=CDLL(str(library.resolve()))
    f=lib.fk_strict_pull_canary
    f.argtypes=[c_int,c_int,c_void_p,c_void_p,c_void_p]
    f.restype=c_int
    results={}
    for p,i in FIELDS.items():
        b=residues(B,p,i)
        assert np.array_equal(b,b.T) and np.count_nonzero(b)==16
        assert np.max(np.count_nonzero(b,axis=1))==1
        def lut(A):
            idx=A.argmax(axis=1)
            return np.ascontiguousarray(np.r_[idx,A[np.arange(32),idx]],dtype="<i4")
        def run(A):
            a=lut(A)
            ans=np.empty((len(inp),29),dtype="<u4")
            t=perf_counter()
            if (rc:=f(len(inp),p,inp.ctypes.data,a.ctypes.data,ans.ctypes.data)):
                raise RuntimeError(f"CUDA PBW route launch failed with code {rc}")
            return ans,perf_counter()-t

        dev,s=run(b)
        t=perf_counter()
        oracle,forward,transpose=adjoint(b,p)
        for z,(w,a,b0,c0) in zip(dev,test,strict=True):
            assert 0<=z[0]<=14
            got={int(k):int(v) for k,v in z[1:1+2*z[0]].reshape(-1,2) if v}
            op=(a,) if b0<0 else (a,b0,c0)
            assert got==dict(oracle(w,op)),(p,w,op)
        cpu=perf_counter()-t
        mod=b.copy()
        j,k=np.argwhere(b)[0]
        mod[j,k]=mod[k,j]=(-b[j,k])%p
        mutated,_=run(mod)
        changed=int(np.count_nonzero(np.any(dev!=mutated,axis=1)))
        assert changed
        results[str(p)]=dict(route_checks=len(test),actual_readout_words=len(words),
                             full_operator_sweep_words=len(focus),changed_routes_under_mutation=changed,
                             CPU_oracle_seconds=cpu,CUDA_launch_and_transfer_seconds=s,
                             signed_route_bytes_sha256=sha256(dev.tobytes()).hexdigest(),
                             independent_forward_controls=forward,independent_transpose_controls=transpose)
    return dict(schema="11d-literal-strict-Rarita-CUDA-PBW-route-canary-v1",fields=results,
                actual_output_rows_sha256=sha256(r).hexdigest(),
                compiled_library_sha256=sha256(library.read_bytes()).hexdigest(),
                complete_sparse_pullback_claim=False)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for k in ("library","clifford","metric","rows","out"):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    z=check(a.library,a.clifford,a.metric,a.rows)
    with a.out.open("x") as f:
        json.dump(z,f,indent=2,sort_keys=True)
        f.write("\n")
    print(json.dumps(z),flush=True)
