#!/usr/bin/env python3
"""Resolve the small characteristic-zero remainder of the degree-three vertex symbol."""

import argparse
from ctypes import CDLL,c_long,c_ulong,c_void_p
from hashlib import sha256
import json
from math import lcm
from pathlib import Path

import numpy as np

from check_descendant_literal_origin_mass_shell import momenta, shift
from lift_frozen_flat_a3_radical_rank import lift
from solve_descendant_global_origin import Global, sha
from solve_descendant_prolongations import Q, axpy
from verify_primitive_curvature_local_resolution import clifford, slash, wedge


def targets(g,degree=3,readout='mass-shell'):
    cols={inds:11*i for i,inds in enumerate(momenta(degree))}
    axes=[tuple(int(a==b) for a in range(11)) for b in range(11)]
    ids={mask:k for k,mask in enumerate(g.rr)}
    prefixes=momenta(degree-2)
    arr=np.zeros((len(prefixes)*55, len(cols)*11),dtype=np.int32)
    for v,pr in enumerate(prefixes):
        for i in range(11):
            for j in range(11):
                m=tuple(sorted((*pr,i,j)))
                for a in range(11):
                    s=shift(g,m)^g.gx[a]
                    x={(1<<a,s):Q(1)}
                    y=slash(g.g,axes[j],x)
                    axpy(y,clifford(g.g,wedge(axes[j],x,True),True),
                         Q(-2,9) if readout=='mass-shell' else Q(1))
                    for (mask,t),coeff in wedge(axes[i],y).items():
                        assert t==shift(g,pr)^g.flips[mask]
                        u=9*coeff
                        assert u.denominator==1
                        arr[v*55+ids[mask],cols[m]+a]+=int(u)
    return arr


def kernel(a, library, nullity):
    prime=2147483647
    M=np.ascontiguousarray(a.T,dtype=np.int32)
    act=CDLL(str(library)).frozen_socle_left_nullspace
    act.argtypes=[c_void_p,c_long,c_long,c_ulong,c_void_p,c_long]
    act.restype=c_long
    ans=np.empty((nullity,len(M)),dtype=np.uint64)
    assert act(M.ctypes.data,*M.shape,prime,ans.ctypes.data,nullity)==nullity
    free=np.any(ans==1,axis=0)&(np.count_nonzero(ans,axis=0)==1)
    assert np.all(np.any(ans[:,free]==1,axis=1))
    vs=[]
    for row in ans:
        rr=[lift(int(x),prime) for x in row]
        scale=lcm(*(z[1] for z in rr))
        vs.append([k*(scale//d) for k,d in rr])
    x=np.asarray(vs,dtype=np.int64)
    assert np.max(np.abs(x))*np.max(np.abs(a))*a.shape[1]<2**63
    rows,cols=np.nonzero(a)
    nnz=np.bincount(rows,minlength=a.shape[0])
    assert not np.add.reduceat(a[rows,cols,None]*x.T[cols],np.cumsum(nnz)[nnz!=0]-nnz[nnz!=0],axis=0).any()
    return x


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('fixture','replay','library','output'):
        p.add_argument(name,type=Path)
    p.add_argument('--degree',choices=(1,2,3),type=int,default=3)
    p.add_argument('--readout',choices=('mass-shell','uncurled-metric'),default='mass-shell')
    a=p.parse_args()
    g=Global(json.loads(a.fixture.read_text()))
    path=a.replay
    d=a.degree
    rows,cols,rk={1:(77,121,66),2:(792,726,671),3:(4642,3146,3136)}[d]
    def operand(p):
        tag=f'sym-d{d}-p{p}'
        meta=json.loads((path/(tag+'.json')).read_text())
        device=json.loads((path/(tag+'-gpu.json')).read_text())
        assert meta['fixture_sha256']==sha(a.fixture)
        assert device['rank']==rk and (meta['rows'],meta['columns'])==(rows,cols)
        raw=(path/(tag+'.u16c')).read_bytes()
        assert sha256(raw).hexdigest()==meta['operand_sha256']
        return np.frombuffer(raw,dtype='<u2').reshape((rows,cols),order='F').astype(np.int32)
    mod257,mod509=operand(257),operand(509)
    raw=(2*mod509+254)%509-254
    assert np.max(np.abs(raw))<=52 and np.array_equal(raw%257,(2*mod257)%257)
    N=kernel(raw,a.library,cols-rk)
    Y=targets(g,d,a.readout) if d>=2 else np.zeros((0,cols),dtype=np.int32)
    z=Y.astype(np.int64)@N.T
    from solve_descendant_prolongations import echelon
    r=len(echelon({i:Q(int(v)) for i,v in enumerate(row) if v} for row in z))
    out=dict(schema='11d-vertex-exact-symmetric-remainder-v2',degree=d,readout=a.readout,
             fixture_sha256=sha(a.fixture),integer_symmetric_matrix_sha256=sha256(raw.astype('<i4').tobytes()).hexdigest(),
             integer_target_matrix_sha256=sha256(Y.astype('<i4').tobytes()).hexdigest(),
             exact_rank=rk,kernel_dimension=cols-rk,kernel_vectors=N.tolist(),
             target_momentum_multiplier_degree=(d-2 if d>=2 else None),
             target_rows_tested=len(z),target_rank_on_remainder=r,
             nonzero_target_rows=int(np.count_nonzero(np.any(z,axis=1))),
             scope='Exact remainder of the symmetric gamma-traceless symbol and its specified curl readout, not a solution of higher superspace equations.')
    a.output.write_text(json.dumps(out,separators=(',',':'),sort_keys=True)+'\n')
    print({k:v for k,v in out.items() if k!='kernel_vectors'},flush=True)


if __name__=='__main__':
    main()
