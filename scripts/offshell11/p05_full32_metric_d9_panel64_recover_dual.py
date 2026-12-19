#!/usr/bin/env python3
"""Recover only the missing 31110 left-one carry by four literal dual checkpoints."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json
import resource
from time import monotonic

import numpy as np

from p05_full32_metric_d9_disjoint_panels import A, B, N, P, Q, R, TARGET
from p05_full32_metric_d9_momentum_transpose_d2 import left_transpose

SEED='d9bc41aaa734cf9faac75ec38c4f26c00a79ec1be6178f0376d546220b0bd13c'
BLOCKED='40081a456832a802ac7e18d134a55798bb82a9c1d1b389a84d7664fa0cc31b3f'
LEFT0=('symmetric_traceless','31110',0,0,'full')
LEFT1=('symmetric_traceless','31110',1,0,'full')


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('seed','blocked','target','out','splice'):
        p.add_argument(k,type=Path)
    p.add_argument('--resume-from',type=Path)
    a=p.parse_args()
    st=monotonic()
    assert all(N.W.digest(f)==h for f,h in ((a.seed,SEED),(a.blocked,BLOCKED),(a.target,TARGET)))
    assert not a.out.exists() and not a.splice.exists()
    seed,prior,target=map(A.load,(a.seed,a.blocked,a.target))
    assert prior['parent']==SEED and prior['target_sha256']==TARGET
    rows=list(range(64,68))
    assert [prior['start'],prior['stop']]==[64,68]
    assert prior['blocker']['stage']==['current kernel pivot',list(LEFT1)]
    basis=seed['carried_basis']
    assert basis['unit']==55197
    assert basis['kernel_coefficients'][basis['kernel_pivots'].index(list(LEFT1))]==57639
    lit={tuple(z['id']):z for z in prior['literal_reads']}
    assert len(lit)==21 and sum(len(t['values']) for t in lit.values())==84 and LEFT1 not in lit
    control=lit[LEFT0]
    assert control['rows']==rows and control['values']==[0,24611,0,54726]
    assert control['proof']['raw']['original_norm']==40360
    assert not prior['weighted_groups'] and not prior['attempts']
    coord=Q.DOC/'p05_full32_metric_d9_compact_full_chart-20261203-ledger.json.gz'
    assert N.W.digest(coord)==B.CHART
    ch=json.loads(gzip.decompress(coord.read_bytes()))['coordinate_rows']
    assert all(target['targets'][j]['coordinate']==ch[j] for j in rows)
    words=[tuple(ch[j]['word']) for j in rows]
    out=dict(schema='p05-panel64-missing-tuple-dual-v1',prior=BLOCKED,seed=SEED,target_sha256=TARGET,
             rows=rows,word_labels=words,missing_id=LEFT1,witness_weight=57639,
             committed_values=84,raw_right_norm=40360,committed_left0=control['values'],checkpoints=[])
    if a.resume_from:
        old=A.load(a.resume_from)
        assert old['prior']==BLOCKED and old['rows']==rows
        out=old
        out['resumed_from']=N.W.digest(a.resume_from)
        if 'blocker' in out:
            out.setdefault('earlier_blockers',[]).append(out.pop('blocker'))
    def save():
        out.update(seconds=monotonic()-st,rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        tmp=a.out.with_suffix('.tmp')
        tmp.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
        tmp.replace(a.out)
    save()
    reader=R.Reader(words)
    f,le,ri,n=reader.high('symmetric_traceless','31110')
    assert n==control['proof']['normalization']
    norm=n['copy_normalization']
    assert norm['change_matrix'][0]==[1,0,0,0,0]
    assert norm['original_highest_copy_gram'][0][0]==norm['unit_pivots'][0]==40360
    pp,plan,_=reader.data('symmetric_traceless','31110','full',f)
    assert len(pp)==control['proof']['packets']==1102
    try:
        R.S.weyl=B.weyl
        rhs,rr=R.S.full_right(f,plan,ri[0],pp,Q.CAP)
    except RuntimeError as exc:
        out['blocker']=dict(stage='single raw right response',detail=repr(exc))
        save()
        return
    assert rr['norm_inverse']==pow(40360,-1,P)
    assert rr['moves']==control['proof']['right_moves']==2364182
    out.update(shared_right=rr,highest_normalization=n,folded_packets=len(pp),
               partition=[[j] for j in rows],non_additive_right_reused_in_each_cap=True)
    done=set(j['row'] for j in out['checkpoints'])
    for i,row in enumerate(rows):
        if row in done:
            continue
        sub={j:{k:x for k,x in d.items() if pp[k][0]==i} for j,d in rhs.items()}
        sub={j:d for j,d in sub.items() if d}
        try:
            value,l=left_transpose(f,plan,[le[1],le[0]],pp,sub,Q.CAP-rr['moves'])
        except RuntimeError as exc:
            out['blocker']=dict(stage='literal exterior transpose on one row',row=row,detail=repr(exc))
            save()
            return
        # The second pairing is a check on the same transposed covector,
        # not a repeated exterior descent of the committed left-0 column.
        assert value[1]==control['values'][i]
        out['checkpoints'].append(dict(row=row,left1=value[0],left0_control=value[1],
                                      transpose=l,metered_cap=rr['moves']+l['moves']))
        save()
        print(row,value,'moves',l['moves'],flush=True)
    by={k['row']:k['left1'] for k in out['checkpoints']}
    vals=[by[j] for j in rows]
    out.update(missing_values=vals,completed=True,
               new_left_descendant_moves=sum(t['transpose']['moves'] for t in out['checkpoints']))
    save()
    old_cache={tuple(k):v for k,v in prior['raw_cache']}
    assert all(old_cache.get(LEFT1,[None]*26)[j-42] is None for j in rows)
    template=old_cache.get(LEFT1,[None]*26)
    assert len(template)==26
    old_cache[LEFT1]=template[:22]+vals
    extension=dict(id=LEFT1,rows=rows,values=vals,proof={
        'route':'single shared right and four disjoint exterior duals',
        'right_moves_counted_once':rr['moves'],'exterior_moves_total':out['new_left_descendant_moves'],
        'largest_transaction_moves':max(t['metered_cap'] for t in out['checkpoints']),
        'dual_sha256':N.W.digest(a.out),'raw_norm':40360,'checkpoints':out['checkpoints'],
        'normalization':n})
    # Preserve original blocker as metadata; the normal resume path moves
    # it to the history before finishing the weighted direct contribution.
    prior['raw_cache']=[(k,v) for k,v in old_cache.items()]
    prior['literal_reads'].append(extension)
    prior['carry_dual_recovery']=N.W.digest(a.out)
    a.splice.write_text(json.dumps(prior,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
