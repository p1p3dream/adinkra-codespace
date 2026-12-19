#!/usr/bin/env python3
"""Reassemble saved exact digits and verify the signed equations modulo p^k."""
import argparse
from pathlib import Path
import struct

import numpy as np

from frozen_Maxwell_signed_limbs import decode_signed
from reconstruct_frozen_flat30_gaussian import packet
from run_frozen_flat_top_leading import load, put, sh


def assemble(root,digits,last=None,coefficients_only=False):
    C=load(digits/'prime-power-status.json')
    if last is None:last=C['digits_verified']
    assert 1<=last<=C['digits_verified']
    ref=root/f"p{C['prime']}"
    b,x,seal=packet(ref/'fixed/gaussian')
    assert C['anchor_receipt_sha256']==seal and C['prime']==b['prime']
    s=root/'gaussian-inputs/signed'
    assert C['signed_layout_sha256']==sh(s/'layout.json')
    tokens=load(s/'layout.json')['leading_source_anchor_cases']
    earlier=root/'gaussian-inputs/earlier/exact-leading-sources.npz'
    assert C['earlier_sha256']==sh(earlier)
    E=np.load(earlier)['X'].astype(object)
    h,k=E.shape; n=k+sum(v['columns'] for v in tokens)
    normal=list(range(k)); pos=k
    for v in tokens:
        r=load(ref/f"{v['name']}.basis.json")
        ii=r['independent_identity_rows']
        assert len(ii)==v['independent_Hom_dimension'] and len(set(ii))==len(ii)
        assert all(0<=i<v['columns'] for i in ii)
        normal.extend(pos+i for i in ii);pos+=v['columns']
    assert pos==n
    pp=C['prime'];d=np.zeros((len(normal) if coefficients_only else n,2),dtype=object)
    for c in list(reversed(C['digits'][:last])):
        j=c['digit']; f=digits/f'digit-{j:04d}.npy'
        assert sh(f)==c['digit_sha256']
        a=np.load(f)
        assert a.shape==(n,2) and a.dtype==np.uint16 and a.max()<pp
        d*=pp;d+=a[normal] if coefficients_only else a
    modulus=pp**last
    Y={'coefficients':d if coefficients_only else d[normal]}
    if not coefficients_only:
        Y['weighted_source']=np.vstack((np.remainder(E@d[:k],modulus),d[k:]))
    assert all(np.array_equal(z%pp,x[k]) for k,z in Y.items())
    P=load(root/'common-pivots.json')
    assert sh(root/'common-pivots.json')==b['common_pivots_sha256']
    free=np.setdiff1d(np.arange(len(Y['coefficients'])),P['pivot_columns'])
    assert not np.any(Y['coefficients'][free])
    return C,b,Y,modulus


def verify(root,digits,out,last=None):
    C,b,Y,power=assemble(root,digits,last)
    y=Y['weighted_source']
    s=root/'gaussian-inputs/signed'
    tokens=load(s/'layout.json')['leading_source_anchor_cases']
    begin=len(y)-sum(v['columns'] for v in tokens)
    check={}
    for c in tokens:
        f=s/c['signed_coo'];assert sh(f)==c['signed_sha256']
        with f.open('rb') as a:
            magic,m,n,k=struct.unpack('<8sQQQ',a.read(32))
            assert magic==b'FKRSIG01' and m==c['rows'] and n==c['columns']
            z=np.fromfile(a,dtype=[('i','<u8'),('a','<i8')])
        assert len(z)==k
        v=np.zeros((m,2),dtype=object)
        w=y[begin:begin+n];begin+=n
        for t in np.array_split(z,(len(z)+131071)//131072):
            r=t['i']%m;d=t['i']//m
            np.add.at(v,r.astype(np.int64),t['a'][:,None].astype(object)*w[d])
        assert not np.any(v%power)
        check[c['name']]=dict(nonzero_residuals=0,rows=m,coefficient_terms=k)
    cache=root/'fixed-square-cache'
    db=load(cache/'literal-square-operator.json')
    f=cache/'literal-square-operator.npz'
    assert sh(f)==db['operator_sha256'] and db['literal_pivots_sha256']==b['common_pivots_sha256']
    with np.load(f) as z:
        ab=[decode_signed({k:z[f'{s}_{k}'] for k in ('values','signed_limbs') if f'{s}_{k}' in z})
            for s in ('real','imag')]
        o,ii,den,rhs=(z[k] for k in ('offsets','indices','denominators','rhs'))
        n=len(rhs)
        for j in range(n):
            sl=slice(o[j],o[j+1]);vals=y[ii[sl]]
            r,t=(v[sl].astype(object) for v in ab)
            v1=r@vals[:,0]-t@vals[:,1]-int(den[j])*int(rhs[j,0])
            v2=r@vals[:,1]+t@vals[:,0]-int(den[j])*int(rhs[j,1])
            assert v1%power==v2%power==0
    put(out,dict(modulus=str(power),modulus_bits=power.bit_length(),lift_status_sha256=sh(digits/'prime-power-status.json'),
        signed_root_checks=check,verified_exact_integer_literal_pivot_rows=n,
        all_signed_root_and_literal_pivot_residuals_zero_mod_power=True,
        full_literal_layout_claim=False,characteristic_zero_claim=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('root','digits','out'):p.add_argument(k,type=Path)
    p.add_argument('--last',type=int)
    verify(**vars(p.parse_args()))
