#!/usr/bin/env python3
"""Check literal scale A3 injectivity on the actual null radical socle."""
import argparse
from ctypes import CDLL,c_void_p,c_long,c_ulong
import hashlib
import json
from pathlib import Path

import numpy as np

from check_frozen_null_socle_source_preimage import PLAN_SHA,ds
from check_frozen_null_source_high_grades import scalar_templates
from evaluate_frozen_null_next_frame_potentials import action
from run_g27_cartan_stonkbot import publish
from solve_descendant_reduced_null_module import derivative,mul
from verify_descendant_prolongation_certificate import sha


def build(A):
    mask64=(1<<16)-1
    terms={}
    for q,R in A.items():
        U={w:c for (j,w),c in R.items() if w<=mask64}
        if U:terms[q]=U
    keys=sorted(terms)
    out=np.zeros((len(keys),256,256,2),dtype=np.int64)
    for k,q in enumerate(keys):
        for w,c in terms[q].items():
            seq=ds(w)
            y,re,im=action(seq)
            out[k,y,np.arange(256),0]+=c*re
            out[k,y,np.arange(256),1]+=c*im
    replay=np.zeros_like(out)
    # Independent signed right-to-left action on the source Cartan occupation.
    for k,q in enumerate(keys):
        for s in range(256):
            for w,c in terms[q].items():
                seq=ds(w)
                y=s
                for d in seq:y^=1<<(d//2)
                t=y;z=(1,0)
                for d in seq:
                    t,x=derivative(d,t);z=mul(z,x)
                assert t==s
                replay[k,y,s,0]+=c*z[0]
                replay[k,y,s,1]+=c*z[1]
    assert np.array_equal(out,replay)
    return keys,out,terms


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','flint','output'):a.add_argument(k,type=Path)
    a.add_argument('--stage',type=Path)
    z=a.parse_args()
    d=z.results/'physical-fk-pure-primitive-source-20261119'
    f={'clifford':d/'null-clifford-section-complete-fixture.json','plan':d/'strict-A3-formal-plan.bin',
       'joint_curvature_kernel':z.results/'post-hook-physical-x5-full-joint-77-20261119'/
       'B5-10001-correction'/'ordinary-null-weyl-77'/'full-direct-joint-77'/
       'no-arbitrary-scale-completion'/'exact-scale-matter-kernel.json'}
    cl=json.loads(f['clifford'].read_bytes())
    plan=f['plan'].read_bytes();assert sha(f['plan'])==PLAN_SHA
    A=scalar_templates(cl,plan)
    labs,B,T=build(A)
    print('literal components',len(labs),'PBW terms',sum(map(len,T.values())),flush=True)
    rank=CDLL(str(z.flint)).frozen_socle_rank
    rank.argtypes=[c_void_p,c_long,c_long,c_ulong];rank.restype=c_long
    out=[]
    for p in (257,509):
        i=next(x for x in range(p) if x*x%p==p-1)
        arr=np.ascontiguousarray((B[...,0]+i*B[...,1]).reshape(-1,256)%p,dtype=np.int32)
        r=rank(arr.ctypes.data,*arr.shape,p)
        assert r==256,(p,r)
        x={'prime':p,'i':i,'rows':arr.shape[0],'columns':arr.shape[1],'rank':r,
           'matrix_i32_sha256':hashlib.sha256(memoryview(arr)).hexdigest()}
        if z.stage is not None:
            z.stage.mkdir(parents=True,exist_ok=True)
            np.save(z.stage/f'prime-{p}.npy',arr.astype('<u2'),allow_pickle=False)
        out.append(x)
    cert={'schema':'11d-literal-scale-A3-null-socle-injectivity-v1','inputs':{k:sha(v) for k,v in f.items()},
          'literal_A3_form_masks_on_socle':labs,'basis_active_dimension':256,
          'exact_socle_rank_per_minimal_column':256,'independent_ordered_action_replay':True,
          'active_A3_terms':sum(map(len,T.values())),
          'literal_Gaussian_integer_cells_verified':B.size,
          'results':out,'scope':'Literal scale A3 restricted to radical degree 16. Combined with the exact simultaneous scale-only curvature kernel, this implies full scalar potential injectivity on the regular null coefficient fibre.'}
    publish(z.output,cert)
    print(out,flush=True)


if __name__=='__main__':
    main()
