#!/usr/bin/env python3
"""Replay the indexed transpose recovery and all 84 original cells."""
from argparse import ArgumentParser
from pathlib import Path
import json

from p05_full32_metric_d9_panel64_recover_dual import A, N, P, Q, SEED, BLOCKED, LEFT0, LEFT1


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('seed','blocked','dual','splice','out'):
        p.add_argument(k,type=Path)
    a=p.parse_args()
    assert N.W.digest(a.seed)==SEED and N.W.digest(a.blocked)==BLOCKED
    s,p,d,n=map(A.load,(a.seed,a.blocked,a.dual,a.splice))
    assert d['prior']==BLOCKED and d['seed']==SEED and d['completed']
    assert n['carry_dual_recovery']==N.W.digest(a.dual)
    assert n['literal_reads'][:-1]==p['literal_reads']
    assert sum(len(r['values']) for r in n['literal_reads'][:-1])==84
    by={tuple(r['id']):r for r in p['literal_reads']}
    ctrl=by[LEFT0]
    assert list(LEFT1)==d['missing_id']==n['literal_reads'][-1]['id']
    assert ctrl['proof']['normalization']==d['highest_normalization']
    c=ctrl['proof']['normalization']['copy_normalization']
    assert c['change_matrix'][0]==[1,0,0,0,0]
    assert c['original_highest_copy_gram'][0][0]==c['unit_pivots'][0]==d['raw_right_norm']==40360
    assert d['shared_right']['norm_inverse']==pow(40360,-1,P)
    assert [a['row'] for a in d['checkpoints']]==ctrl['rows']==[64,65,66,67]
    assert [a['left0_control'] for a in d['checkpoints']]==ctrl['values']==[0,24611,0,54726]
    vals=[a['left1'] for a in d['checkpoints']]
    assert vals==d['missing_values']==n['literal_reads'][-1]['values']
    assert all(a['metered_cap']==d['shared_right']['moves']+a['transpose']['moves']<=Q.CAP
               and a['transpose']['peak']<=2_000_000 for a in d['checkpoints'])
    old={tuple(k):v for k,v in p['raw_cache']}
    new={tuple(k):v for k,v in n['raw_cache']}
    assert all(new[k]==v for k,v in old.items() if k!=LEFT1)
    assert new[LEFT1][:22]==old[LEFT1][:22] and new[LEFT1][22:]==vals
    weights=dict((tuple(k),v) for k,v in zip(s['carried_basis']['kernel_pivots'],
                                           s['carried_basis']['kernel_coefficients'],strict=True))
    assert set(weights)=={*by.keys(),LEFT1} and weights[LEFT1]==57639
    pc=[sum(weights[k]*r['values'][i] for k,r in by.items())%P for i in range(4)]
    z=[(c+weights[LEFT1]*v)%P for c,v in zip(pc,vals,strict=True)]
    out=dict(schema='p05-panel64-missing-tuple-dual-audit-v1',prior=BLOCKED,seed=SEED,
             dual=N.W.digest(a.dual),splice=N.W.digest(a.splice),committed_cells_unchanged=84,
             rows=ctrl['rows'],missing_tuple=LEFT1,raw_norm=40360,values=vals,
             cached_control=ctrl['values'],weight=57639,partial_kernel_before=pc,
             full_kernel_contribution=z,shared_right_moves=d['shared_right']['moves'],
             complete_dual_moves=d['new_left_descendant_moves'],
             max_transaction_moves=max(a['metered_cap'] for a in d['checkpoints']),
             seconds=d['seconds'],rss_bytes=d['rss_bytes'])
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
