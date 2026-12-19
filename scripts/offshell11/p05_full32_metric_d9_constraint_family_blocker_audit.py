#!/usr/bin/env python3
"""Bind the stopped family run and reassemble only its raw constraint rows."""
from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
import gzip
import json
import numpy as np

from p05_full32_metric_d9_constraint_family import A,DOC,P,Q,L,RAW101,PRIOR,sha,WeylFrame,right_rows,H,INVENTORY

ATTEMPT='71a1cc2b7e15a1d1335499f88b9751ba2e2975848c667f296f07acd434c06ff9'


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('attempt',type=Path)
    p.add_argument('static_H',type=Path)
    a=p.parse_args()
    assert sha(a.attempt)==ATTEMPT
    d=A.load(a.attempt)
    assert d['prior']==PRIOR and d['retained101']==RAW101 and d['unchanged_selected_crosses']==400
    assert d['target']==[51509,25820]
    b,c=d['prices']
    assert (b['family'],c['family'])==('two_form_full','weyl_direct')
    assert b['blocker']['stage']=='selected Gram' and '15000020' in b['blocker']['detail']
    assert b['packets']==[223,223] and 'left_price' not in b
    assert not c.get('blocker') and c['packets']==[19,19]
    f=c['left_price']
    assert f['signed_control']['compared_nonzero']
    assert c['feasible_price']==c['selected_gram_plan_moves']+f['selected_gram_rhs_work']+f['charged_through_seeds']==3130308
    z=d['selected']
    assert z['family']=='weyl_direct' and not z['complete'] and not z['axes']
    assert all([v['axis'] for v in s['axes']]==[1,2] for s in z['left_results'])
    assert [s['left_copy'] for s in z['left_results']]==[0,1]
    assert [s['axes'][-1]['physical_charge'] for s in z['left_results']]==[3448569,6600724]
    assert all(t['right']['highest_entries']==900 for s in z['left_results'] for t in s['axes'])
    assert d['blocker']=={'stage':'sparse row-space certificate','detail':"RuntimeError('constraint arithmetic cap; rank 7731; counted 15000002; pivot live 82551')"}
    h=next(z for z in A.load(INVENTORY)['inventory'] if tuple(z['highest_weight'])==H)
    assert h['right_multiplicity']==24 and h['left_multiplicity']==2
    keys,rows=right_rows(WeylFrame())
    counts=Counter(map(len,rows))
    assert (len(rows),len(keys),sum(map(len,rows)))==(17755,7758,53943)
    payload=dict(keys=keys,H=[sorted(t.items()) for t in rows],constraint_family='direct Weyl 32111')
    a.static_H.write_bytes(gzip.compress((json.dumps(payload,sort_keys=True,separators=(',',':'))+'\n').encode(),mtime=0))
    print(json.dumps(dict(schema='p05-d9-constraint-family-blocker-audit-v1',attempt=ATTEMPT,prime=P,
                          static_H=sha(a.static_H),matrix_shape=[len(rows),len(keys)],nnz=sum(map(len,rows)),
                          nnz_per_row_histogram=counts,predicted_rank=7758-24,rank_at_cap=7731,
                          remaining_ranks_at_stop=3,highest_character=h,inventory=sha(INVENTORY),
                          failed_before_query_reduction=True,no_raw_covector_arrays_saved_in_attempt=True,
                          two_form_first_blocker=b['blocker'],weyl_selected_physical_charge=6600724,
                          weyl_first_blocker=d['blocker'],no_gain_or_annihilation_certified=True,
                          retained_101=RAW101,retained_selected_crosses=400),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
