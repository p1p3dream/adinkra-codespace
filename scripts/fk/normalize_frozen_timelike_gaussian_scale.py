#!/usr/bin/env python3
"""Correct the scalar-only matter panel of exact Gaussian timelike matrices."""
import argparse
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish
from seal_frozen_timelike_gaussian_Cartan import gaussian_rank,gaussian_rank_native
from verify_descendant_prolongation_certificate import sha


def main():
    a=argparse.ArgumentParser(description=__doc__)
    for k in ('plan','old','new'):a.add_argument(k,type=Path)
    a.add_argument('--flint',type=Path)
    z=a.parse_args()
    p={tuple(q['doubled_weight']):q for q in json.loads(z.plan.read_bytes())['blocks']}
    R=json.loads(z.old.read_bytes())
    assert not R.get('scale_bank_uses_typed_metric_normalization')
    for q in R['blocks']:
        w=tuple(q['doubled_weight']);t=p[w]
        M=q['D_times_joint_Gaussian_matrix']
        h,n,s=(t[k] for k in ('metric_rows','columns','scale_columns'))
        assert (q['metric_rows'],q['columns'])==(h,n)
        for row in M[h:]:
            for j in range(n-s,n):
                x,y=row[j]
                assert x%2==y%2==0
                row[j]=(-11*y//2,11*x//2)
        if z.flint:
            r=gaussian_rank_native(M,z.flint);metric=gaussian_rank_native(M[:h],z.flint)
            minor=None
        else:
            r,minor=gaussian_rank(M);metric,_=gaussian_rank(M[:h])
        assert metric==t['exact_metric_rank'] and r<=t['joint_rank_upper_bound']
        q.update(exact_joint_rank=r,exact_metric_rank=metric,nonzero_fraction_free_pivots=minor)
        if 'literal_A3_row_as_exact_linear_combination_of_metric_rows' in q:
            assert s==0
        print(w,r,s,flush=True)
    R.update(schema='11d-frozen-timelike-exact-Gaussian-dyadic-Cartan-v2',
             scale_bank_uses_typed_metric_normalization=True,
             legacy_exact_receipt_sha256=sha(z.old),
             rank_library_sha256=sha(z.flint) if z.flint else None)
    publish(z.new,R)


if __name__=='__main__':
    main()
