#!/usr/bin/env python3
"""Check exact held-out literal rows at a sealed prime-power solution."""
import argparse
from pathlib import Path
import numpy as np

from frozen_Maxwell_signed_limbs import decode_signed
from run_frozen_flat_top_leading import load, put, sh


def choose(template,pivot,out,count):
    d=load(template/'band-device.json');s=load(template/'band-stage.json')
    assert d['input_sha256']==sh(template/'band-stage.json')
    f=template/f"band-mod{d['prime']}.npz";assert sh(f)==d['output_sha256']
    a=load(pivot);m=a['metric_rows'];n=a['A3_rows']
    exclude=set(a['pivot_rows'])
    rng=np.random.default_rng(602341)
    with np.load(f) as z:
        metric,form=z['metric'],z['A3']
        assert (len(metric),len(form))==(m,n)
        ids=[]
        for arr,start in ((metric,0),(form,m)):
            nonzero=np.flatnonzero(np.any(arr,axis=1))+start
            choices=np.array([v for v in nonzero if v not in exclude],dtype=np.int64)
            ids.extend(rng.choice(choices,min(count,len(choices)),replace=False).tolist())
    ids.sort()
    put(out,dict(original_shape=a['original_shape'],metric_rows=m,A3_rows=n,pivot_rows=ids,
        pivot_columns=a['pivot_columns'],rank=len(ids),original_pivots_sha256=sh(pivot),
        out_of_sample_nonzero_field_rows=len(ids),source_field_prime=d['prime']))


def verify(root,digits,rowlist,cache,out):
    from verify_frozen_flat30_prime_power import assemble
    C,b,Y,modulus=assemble(root,digits)
    key=load(rowlist)
    assert key['original_pivots_sha256']==b['common_pivots_sha256']
    assert not set(key['pivot_rows'])&set(load(root/'common-pivots.json')['pivot_rows'])
    d=load(cache/'literal-square-operator.json'); f=cache/'literal-square-operator.npz'
    assert d['source_coordinates_sha256']==b['source_coordinates_sha256']
    assert d['literal_pivots_sha256']==sh(rowlist) and d['operator_sha256']==sh(f)
    values=Y['weighted_source']
    bad=[]
    with np.load(f) as z:
        G=[decode_signed({k:z[f'{s}_{k}'] for k in ('values','signed_limbs') if f'{s}_{k}' in z})
            for s in ('real','imag')]
        off,idx,den,rhs=(z[k] for k in ('offsets','indices','denominators','rhs'))
        assert len(rhs)==len(key['pivot_rows'])
        for j in range(len(rhs)):
            sl=slice(off[j],off[j+1]);x=values[idx[sl]]
            r,i=(a[sl].astype(object) for a in G)
            v=(r@x[:,0]-i@x[:,1]-int(den[j])*int(rhs[j,0]))%modulus
            w=(i@x[:,0]+r@x[:,1]-int(den[j])*int(rhs[j,1]))%modulus
            if v or w:bad.append(dict(literal_row=key['pivot_rows'][j],re=str(v),im=str(w)))
    put(out,dict(modulus_bits=modulus.bit_length(),rows_tested=len(rhs),
        held_out_rows_sha256=sh(rowlist),operator_sha256=d['operator_sha256'],failures=bad,
        all_sampled_residuals_zero=not bad,full_literal_layout_claim=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);g=p.add_subparsers(dest='action',required=True)
    a=g.add_parser('choose')
    for k in ('template','pivot','out'):a.add_argument(k,type=Path)
    a.add_argument('--count',type=int,default=32)
    a=g.add_parser('verify')
    for k in ('root','digits','rowlist','cache','out'):a.add_argument(k,type=Path)
    z=vars(p.parse_args());globals()[z.pop('action')](**z)
