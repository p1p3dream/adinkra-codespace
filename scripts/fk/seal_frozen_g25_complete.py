#!/usr/bin/env python3
"""Seal the whole frozen grade-25 ordinary null rank and vector quotient counts."""
import argparse
import hashlib
import json
from math import comb
from pathlib import Path
from run_g27_cartan_stonkbot import publish


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory',type=Path)
    d=p.parse_args().directory
    names=('frozen-null-g25-paired-Tb-and-U-rank-lower-bound.json','frozen-null-g25-Hminus1-invariant-GPU.json',
           'frozen-null-g25-metric-triangular-exact.json','frozen-null-g25-highest-weight-preflight.json')
    raw=[(d/s).read_bytes() for s in names]
    x,b,m,a=map(json.loads,raw)
    assert x['full_joint_grade25_rank_exact'] and x['highest_weight_matter_sectors_at_ceiling']==65
    assert len(b['blocks'])==3 and sum(q['irrep_dimension'] for q in b['blocks'])==256
    assert all(q['added_Hminus1_columns']==1 and q['n_transverse_metric_rows_verified_zero']>0 and
               q['joint_rank_lower_bound']==q['highest_weight_joint_target_ceiling'] for q in b['blocks'])
    assert m['exact_joint_metric_curvature_rank']==6731776
    rank=x['full_joint_grade25_rank_lower_bound']
    assert rank==x['full_joint_grade25_rank_upper_bound']==a['full_ordinary_curvature_rank_ceiling']==13635584
    s=(16*comb(16,5)+144*comb(16,4)+144*comb(16,3)+16*comb(16,2)+comb(16,3))*256
    v=(comb(16,5)+9*comb(16,4)+comb(16,3))*256
    k=s-rank
    out={'schema':'11d-frozen-null-full-grade25-exact-curvature-kernel-v1','grade':25,
         'minimal_active_Clifford_column':256,'full_frozen_source_dimension':s,
         'exact_curvature_rank':rank,'curvature_kernel_dimension':k,'ordinary_vector_gauge_dimension':v,
         'curvature_kernel_mod_vector_gauge_dimension':k-v,'exact_matter_containing_highest_sectors':65,
         'inputs':{n:hashlib.sha256(t).hexdigest() for n,t in zip(names,raw,strict=True)},
         'scope':'Ordinary metric/four-form/strict derived Rarita curvatures of the frozen typed source, one pinned nonzero null momentum, without either hook. No strict polynomial matter gauge lift is supplied.'}
    publish(d/'frozen-null-grade25-complete-ordinary-kernel.json',out)
    print(s,rank,k,v,k-v)


if __name__=='__main__':
    main()
