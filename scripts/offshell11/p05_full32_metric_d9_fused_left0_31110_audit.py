#!/usr/bin/env python3
"""Audit the fixed-left scope, normalized right panel and charged stages."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_fused_left0_31110 import A,B,F,N,P,Q,CHARGE,REMAIN,PREF,ID
from p05_full32_metric_d9_quotient_56 import Reader
from p05_full32_metric_b8_traceless_shapovalov import projection_form


def main():
    p=ArgumentParser(description=__doc__)
    for name in ('first','result','dots','out'):p.add_argument(name,type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    q,x,t=map(A.load,(a.first,a.result,a.dots))
    assert x['parent']==PREF and x['unit75']==34532 and x['fixed_left']==0 and x['other_left_unread']
    assert x['mask_and_preparation_charge']==CHARGE and x['remaining_original_budget']==REMAIN
    assert x['recover_unpersisted_left']==N.W.digest(a.first)
    assert q['fused_progress']==x['fused_progress'] and q['total_charged']==t['charge']==11509547
    assert x['left_dot_digest']==N.W.digest(a.dots)
    table={(j,p):v for j,p,v in t['dots']}
    pl=x['literal_packet_control']
    assert pl['root_path'] and pl['compared_nonzero']
    assert all(table.get((pl['node'],p),0)==v for p,v in pl['literal_packet_dots'])
    assert len(table)==x['fused_progress']['nonzero_dots']
    assert x['fused_progress']['retained_edges']+x['fused_progress']['dropped_edges']==x['counters']['fused_left_signed_transition_tests']
    assert x['total_charged']==1022994+sum(x['counters'].values())<=Q.CAP
    assert x['right_transpose']['sampled_literal_right_coefficients']==128
    reader=Reader([])
    f,e,h,n=reader.high(F,ID[1])
    norms=x['native_norms']
    assert norms==n['copy_normalization']['unit_norms']==[13051,37000,47986,50510]
    vals=[]
    for j,row in enumerate(x['four_normalized_S_values']):
        r=h[j];v=norms[j]
        assert row['id']==[F,'31110',0,j,'full']
        assert projection_form(f,r,B.S.weyl(f,r))==v and row['norm_inverse']==pow(v,-1,P)
        vals.append(row['S'])
    assert vals==[0]*4 and x['fixed_left_zero_only_mod_prime']
    assert 'natural_unit76' not in x
    o=dict(schema='p05-d9-fused-two-form-31110-left0-audit-v1',ledger=N.W.digest(a.result),
           retained_unit=34532,prime=P,fixed_left=0,normalized_S=vals,remaining_left=1,
           mask_charge=CHARGE,route_moves=x['total_charged']-CHARGE,total_charged=x['total_charged'],
           checked_literal_packet_dots=len(pl['literal_packet_dots']),checked_right_coefficients=128,
           all_four_reads_completed=True,no_rank_ceiling=True)
    a.out.write_text(json.dumps(o,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
