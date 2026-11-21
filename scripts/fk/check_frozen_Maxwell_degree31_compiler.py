#!/usr/bin/env python3
"""Compare independently compiled native and Python literal A3 operator slices."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_Maxwell_metric_cleared_top import make_bank
from transport_frozen_Maxwell_receivers import digest


def check(clifford,plan,stage,native,out):
    cl=json.loads(clifford.read_text())
    raw=plan.read_bytes()
    b=np.fromfile(stage/'raw-twoB.i16',dtype='<i2').reshape(32,32,2).astype(np.int64)
    pick=[(1,3,5),(0,7,9),(6,8,10)]
    counted=0
    for s in (16,241):
        p=257
        p2=pow(2,-1,p)
        B=(b[...,0]+s*b[...,1])*p2%p
        m=np.zeros(11,dtype=np.int64)
        m[7],m[8]=1,s
        g=np.fromfile(stage/'gamma.i16',dtype='<i2').reshape(2048,32)
        for k,f in enumerate(pick):
            # The Python oracle module sets P=257 and I=16. Use a direct
            # conjugation check for the negative i embedding.
            if s!=16:
                from check_frozen_Maxwell_metric_cleared_top import __dict__ as oracle
                oracle['I']=s
            fmask=sum(1<<j for j in f)
            C,L,Q=make_bank(cl,plan,fmask,B,m)
            v=np.fromfile(native/f'{k}-cube.bin',dtype='<i2').reshape(320,4960)
            assert np.array_equal(v%p,C)
            w=np.fromfile(native/f'{k}-linear.bin',dtype='<i4').reshape(320,32,2).astype(np.int64)
            assert np.array_equal((w[...,0]+s*w[...,1])*p2%p,L)
            q=np.fromfile(native/f'{k}-scale.bin',dtype='<i4').reshape(497,2).astype(np.int64)
            order=list(combinations(range(32),2))
            x=np.array([(Q[a,b]-Q[b,a])%p for a,b in order])
            assert np.array_equal((q[:-1,0]+s*q[:-1,1])*p2%p,x)
            q0=0
            for o,kind,l,_,_,_,z in struct.iter_unpack('<7i',raw[12:]):
                if o==fmask and kind==2:
                    for j,t in enumerate(g[l]):
                        q0+=11*s*p2*z*(1 if t>0 else -1)*int(B[abs(t)-1,j])
            assert q0%p==int(q[-1,0]+s*q[-1,1])*pow(4,-1,p)%p
            counted+=C.size+L.size+len(order)+1
    meta=dict(schema='11d-frozen-Maxwell-native-literal-A3-compiler-control-v1',
              independent_signed_modular_cells=counted,forms=pick,prime=257,
              embeddings=[16,241],input_plan_sha256=digest(plan),
              input_bytes={f.name:digest(f) for f in sorted(native.glob('*.bin'))})
    out.write_text(json.dumps(meta,indent=2,sort_keys=True)+'\n')
    print(counted,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('clifford','plan','stage','native','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    check(a.clifford,a.plan,a.stage,a.native,a.out)
