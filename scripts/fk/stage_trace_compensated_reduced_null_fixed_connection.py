#!/usr/bin/env python3
"""Exact algebraic kernel of J and literal A3 on its reduced-null Clifford restriction."""
import argparse
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations,product
import json
from pathlib import Path
import struct

import numpy as np

from check_frozen_flat_a3_injectivity import accum
from evaluate_frozen_null_next_frame_potentials import action
from run_g27_cartan_stonkbot import publish
from solve_descendant_prolongations import axpy,echelon,kernel_maps,residue
from verify_descendant_prolongation_certificate import sha
from verify_frozen_null_next_frame_fock import BUCKETS,OFFSET,TAG_BANK,POPS
from verify_primitive_curvature_local_resolution import clifford,wedge

P=(1,1)+(0,)*9
M=lambda axes:sum(1<<j for j in axes)


def scale(x,a):
    return {k:a*v for k,v in x.items() if a*v}


def kernel_and_operators(g):
    T=lambda x:clifford(g,x,False)
    W=lambda x:clifford(g,x,True)
    xor=[x[0][0] for x in g]
    assert xor[0]==xor[1] and xor[0]>=16
    for x,u in zip(g,xor,strict=True):assert [k for k,_ in x]==[s^u for s in range(32)]
    tags=[0]*2048
    for m in range(1,2048):
        a=m&-m
        tags[m]=tags[m^a]^xor[a.bit_length()-1]
    cols=[M(a) for a in combinations(range(11),2)]
    forms=[M(a) for a in combinations(range(11),3)]
    Y=lambda z:T(T(wedge(P,z)))
    banks=defaultdict(list)
    basis=[]
    dims=[]
    for t in range(32):
        U=[(m,t^tags[m]) for m in cols]
        sys=defaultdict(dict)
        for j,k in enumerate(U):
            for (m,s),v in Y({k:1}).items():
                assert s^tags[m]==t^xor[0]
                sys[m,s][j]=v
        rows=echelon(sys.values())
        free,co=kernel_maps(rows,len(U))
        dims.append(len(rows))
        assert len(rows)==10 and len(free)==45
        for f in free:
            Z={u:co[j][f] for j,u in enumerate(U) if f in co[j]}
            assert Z[U[f]]==1 and not Y(Z)
            P2=scale(W(W(T(T(Z)))),Q(1,220))
            P1=scale(W(T(Z)),Q(1,9))
            axpy(P1,W(T(P2)),Q(-1,9))
            P0=dict(Z)
            axpy(P0,P1,-1);axpy(P0,P2,-1)
            assert not T(P0) and not T(T(P1))
            z=scale(P0,Q(25,28))
            axpy(z,P1,Q(11,8))
            out={}
            for (m,s),v in z.items():
                for a,G in enumerate(g):
                    b=1<<a
                    if m&b:continue
                    target=m|b
                    d,x=G[s]
                    assert d==t^tags[target]
                    if d>=16:continue
                    sign=(-1)**((m&(b-1)).bit_count())*(-1 if a==0 else 1)
                    accum(out,target,v*sign*x)
            basis.append((t,Z))
            banks[t>>4].append((t,sorted(out.items())))
    assert len(basis)==1440 and sum(dims)==320
    assert len(banks[0])==len(banks[1])==720
    return basis,forms,tags,banks,dims


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('results','stage','manifest'):
        a.add_argument(k,type=Path)
    a.add_argument('--prime',type=int,default=257,choices=(257,509))
    z=a.parse_args()
    d=z.results/'physical-fk-pure-primitive-source-20261119'
    files={'Clifford':d/'null-clifford-section-complete-fixture.json',
           'combined_gauge_and_symbol':d/'trace-compensator-gauge-and-jets.json',
           'compatible_timelike_formula':d/'trace-compensated-compatible-timelike-image.json',
           'null_trace_section':d/'null-trace-completion-boost-and-section.json'}
    cl=json.loads(files['Clifford'].read_bytes());g=cl['gamma_columns']
    assert cl['reference_momentum']==list(P)
    assert all(r==[2*int(i==j and i<16) for j in range(32)]
               for i,r in enumerate(cl['D_bracket_imaginary_coefficients']))
    basis,forms,tags,banks,dims=kernel_and_operators(g)
    z.stage.mkdir(parents=True,exist_ok=True)
    j0=z.stage/'algebraic-kernel.json'
    publish(j0,{'input_sha256':sha(files['Clifford']),'totals':{'kernel':len(basis),'J_rank':sum(dims)},
                'kernel_by_source_XOR':[(t,[(m,s,str(v)) for (m,s),v in sorted(Z.items())]) for t,Z in basis]})
    results=[]
    p=z.prime
    ii=next(i for i in range(1,p) if i*i%p==p-1)
    data=[action((d,)) for d in range(16)]
    for bit,b,par in product(range(2),range(8),range(2)):
        output=[m for m in forms if tags[m]>>4==bit]
        ords={m:k for k,m in enumerate(output)}
        nr=16*len(output);nc=16*len(banks[bit])
        assert (nr,nc)==((1488,11520) if not bit else (1152,11520))
        packed=[]
        base=np.arange(16,dtype=np.int64)
        for j,(t,A) in enumerate(banks[bit]):
            states=BUCKETS[b^((t&15)>>1),par]
            for m,v in A:
                d=t^tags[m]
                assert d<16
                q,r,i=data[d]
                to=q[states]
                assert np.all(TAG_BANK[to]==(b^((tags[m]&15)>>1))) and np.all(POPS[to]%2==1-par)
                a0=16*ords[m]+OFFSET[to]
                vals=residue(v,p)*(r[states]+ii*i[states])%p
                keep=vals!=0
                x=((16*j+base)*nr+a0)*65536+vals
                packed.append(x[keep].astype('<u8'))
        v=np.sort(np.concatenate(packed))
        assert np.all((v[1:]>>16)>(v[:-1]>>16)) and np.all(v>>16<nr*nc)
        q=z.stage/f'w-{bit}_{b}_{par}.coo'
        with q.open('wb') as h:
            h.write(b'FKRCOO01'+struct.pack('<Q',len(v)));v.tofile(h)
        results.append({'doubled_weight':[bit,b,par],'projection_rows':nr,'source_columns':nc,
                        'target_rows':nr,'wire_format':'FKRCOO01','residue_matrix_sha256':sha(q),
                        'rank_lower_bound':None,'nnz':len(v),'wire_bytes':q.stat().st_size})
        publish(z.manifest,{'schema':'11d-trace-compensated-reduced-null-fixed-J-sparse-v1',
                             'prime':p,'inputs':{k:sha(v) for k,v in files.items()},
                             'algebraic_kernel_sha256':sha(j0),
                             'J_rank':320,'algebraic_connection_kernel_dimension':1440,
                             'active_Fock_dimension':256,'complete_target_rows':165*256,
                             'scope':'Reduced null algebra: literal three-form potential at fixed bare connection, not ordinary curl after dropping a gauge tail.',
                             'blocks':results})
        print(bit,b,par,nr,nc,len(v),flush=True)


if __name__=='__main__':
    main()
