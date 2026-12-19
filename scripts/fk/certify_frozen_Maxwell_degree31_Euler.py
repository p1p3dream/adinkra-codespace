#!/usr/bin/env python3
"""Exact Euler-band verification from two embeddings at every CRT prime."""

import argparse
from fractions import Fraction as Q
import json
from math import lcm,prod
from pathlib import Path

import numpy as np

from reconstruct_frozen_Maxwell_degree31 import basis_certificate, evaluate
from transport_frozen_Maxwell_receivers import digest


def compare(original,new,capacity,exact,bank,out):
    caps=json.loads(capacity.read_text())
    data=json.loads(exact.read_text())
    pset=caps['primes']
    E='Rarita_Euler'
    checks=[]
    ix=set()
    bm=digest(bank)
    for p in pset:
        for s in ('plus','minus'):
            q=new/f'{p}-{s}'
            f=q/'degree31-residues.npz'
            receipt=json.loads((q/'device.json').read_text())
            assert receipt['residues_sha256']==digest(f)
            assert receipt['Euler_bank_sha256']==bm
            assert receipt['input_stage_sha256']==data['inputs']['stage']
            assert receipt['arithmetic_integer_bound']<2**24
            with np.load(f) as A, np.load(original/f'{p}-{s}/degree31-residues.npz') as B:
                for k in ('indices','values','A3_top','full_shape'):
                    assert np.array_equal(A[k],B[k])
                assert len(A['Maxwell_Euler_indices'])==0
                ix.update(map(int,A[E+'_indices']))
            checks.append(dict(prime=p,sign=s,sha256=digest(f),image_i=receipt['i_residue']))
    io=np.array(sorted(ix),dtype=np.int64)
    a,b=(np.zeros((len(io),71),dtype=object) for _ in range(2))
    m=1
    d=caps['descendant_common_denominator_without_primitive_scale']
    for p in pset:
        x,y=[np.zeros((len(io),71),dtype=np.int64) for _ in range(2)]
        for s,z in (('plus',x),('minus',y)):
            v=new/f'{p}-{s}'
            with np.load(v/'degree31-residues.npz') as T:
                z[np.searchsorted(io,T[E+'_indices'])]=T[E+'_values']
        i=next(c['image_i'] for c in checks if (c['prime'],c['sign'])==(p,'plus'))
        t=(x+y)*(d*pow(2,-1,p)%p)%p
        s=(x-y)*(d*pow(2*i,-1,p)%p)%p
        a=a+m*((t-a%p)*pow(m,-1,p)%p)
        b=b+m*((s-b%p)*pow(m,-1,p)%p)
        m*=p
    assert m==prod(pset)==int(caps['prime_product'])
    assert m>2*max(map(int,caps['additional_Euler_numerator_abs_bounds'].values()))
    a,b=(np.where(z>m//2,z-m,z) for z in (a,b))
    assert max(np.abs(a).max(),np.abs(b).max())<=int(caps['additional_Euler_numerator_abs_bounds']['Rarita'])
    rs,cs,_=basis_certificate(a,b,1)
    # The established four selected input columns span the entire descendant
    # row space in the dual sense. Every Euler row must use that exact relation.
    cols=data['descendant_selected_columns']
    u,v=a[:,cols],b[:,cols]
    for k,w in enumerate(data['descendant_row_span_coefficients_in_selected_columns']):
        q=[(Q(x),Q(y)) for x,y in w]
        c=lcm(*(t.denominator for z in q for t in z))
        qr=np.array([int(x*c) for x,_ in q],dtype=object)
        qi=np.array([int(y*c) for _,y in q],dtype=object)
        assert np.array_equal(u@qr-v@qi,c*a[:,k])
        assert np.array_equal(u@qi+v@qr,c*b[:,k])
    x={j:(Q(jr),Q(ji)) for j,jr,ji in data['normalized_witness_in_integer_source_frame']}
    assert all(evaluate(list(zip(r,s,strict=True)),x)==(0,0) for r,s in zip(a,b,strict=True))
    report=dict(schema='11d-frozen-Maxwell-degree31-exact-ordinary-Euler-v1',
        exact_first_descendant_sha256=digest(exact),Euler_capacity_sha256=digest(capacity),
        compiled_Euler_bank_sha256=bm,field_files=checks,
        Maxwell_Euler_rank_degree32_and_30=0,Rarita_Euler_rank_degree31=1,
        Rarita_Euler_exact_nonzero_rows=len(io),
        row_span_certificate_cells=int(a.size),Rarita_Euler_pivot_row=int(io[rs[0]]),
        Rarita_Euler_input_pivot=cs[0],Rarita_Euler_contained_in_unchanged_descendant_row_space=True,
        normalized_first_band_witness_satisfies_all_tested_Euler_rows=True,
        affine_dimension_in_71_inputs_unchanged=57)
    out.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(len(io),a.size,'Euler ranks 0 and 1, unchanged affine dimension 57',flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('original','new','capacity','exact','bank','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    compare(a.original,a.new,a.capacity,a.exact,a.bank,a.out)
