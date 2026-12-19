#!/usr/bin/env python3
"""Read-only consumer trace and literal regression for C(U tau)."""
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel100_103_two_functionals import (
    A,DOC,P,Q,N,L,SUPERSEDED,CORRECTED,context,top_projection,verify_paired_literal,sha,
)

PFX='p05_full32_metric_d9_genuine_panel100_103_two_functionals'
DATE='-20261204.json'
FAILED='005614061c986fa21297d4914aab12cf2b60060dbd1d6e56da52ce698b0547e8'
LA='d3143f09832168941587d56516b76f603c05b3fafb2c7ceb6b303b0b03092515'


def main():
    before=DOC/(PFX+DATE)
    after=DOC/(PFX+'_corrected'+DATE)
    literal=DOC/('p05_full32_metric_d9_materialized_104_two_functionals'+DATE)
    audit=DOC/('p05_full32_metric_d9_materialized_104_two_functionals_audit'+DATE)
    assert [sha(x) for x in (before,after,literal,audit)]==[SUPERSEDED,CORRECTED,FAILED,LA]
    a,b,v,p=map(A.load,(before,after,literal,audit))
    carry=DOC/'p05_full32_metric_d9_materialized_100_weyl_roster-20261203.json'
    _,_,rows,wr,_,_,raw,R,_,U,_,_,W,C,_=context(carry,100)
    ti,_,tt,_=N.top_system()
    key=lambda d:tuple(map(tuple,d['ids']))
    B={key(d):d for d in b['preflight']}
    changed=[]; n=0; nb=0
    assert len(a['preflight'])==len(B)==107
    for x in a['preflight']:
        nb+=1
        y=B[key(x)]
        assert all(x[k]==y[k] for k in x if k!='cached_part')
        n+=len(x['ids'])
        for i,k in enumerate(map(tuple,x['ids'])):
            V0=np.array([z or 0 for z in (raw.get(k,[])+[None]*len(wr))[:len(wr)]])
            low=(L@W%P)@V0%P if x['mode']!='weyl' else np.zeros(2,dtype=np.int64)
            if x['mode']=='direct':
                t=tt[:,ti.index(k)]
                wrong=C@t%P
                right=top_projection(C,U,W@R%P,t)
            else:
                wrong=right=np.zeros(4,dtype=np.int64)
            assert ((low-L@wrong)%P).tolist()==x['cached_part'][i]
            assert ((low-L@right)%P).tolist()==y['cached_part'][i]
            if not np.array_equal(L@wrong%P,L@right%P):
                changed.append(dict(id=k,band=nb,old=x['cached_part'][i],corrected=y['cached_part'][i]))
    assert n==302 and len(changed)==99 and len({z['band'] for z in changed})==39
    assert all(any(x['proxy']) for x in a['preflight'])
    assert len(a['groups'])==1 and len(a['tested'])==10 and a['projected_rank']==4
    assert b['corrected_saved_21111']['corrected']==[[0,0]]*10
    assert p['verified_fresh_raw_entries']==248 and not p['witness_104']
    assert all(x['corrected']==[0,0] for x in p['corrected_21111'])
    examples=[]
    group=v['groups'][0]
    for k in map(tuple,group['ids']):
        z=next(x for x in p['corrected_21111'] if tuple(x['id'])==k)
        t=tt[:,ti.index(k)]
        rr=np.array(raw[k][:42]+[next(x['values'][list(map(tuple,x['ids'])).index(k)] for x in group['entries'] if x['row']==i) for i in range(84,104)])
        actual=verify_paired_literal(L,W,C,rr,U@t%P,z['corrected'])
        assert not actual.any()
        assert not np.array_equal(C@t%P,top_projection(C,U,W@R%P,t))
        try:
            verify_paired_literal(L,W,C,rr,U@t%P,z['superseded'])
        except AssertionError:
            pass
        else:
            raise AssertionError('nonliteral gain was not rejected')
        examples.append(dict(id=k,wrong_top=(C@t%P).tolist(),
                             correct_top=top_projection(C,U,W@R%P,t).tolist(),
                             wrong_pair=z['superseded'],correct_pair=z['corrected'],
                             checked_full_four_rows=actual.tolist()))
    print(json.dumps(dict(schema='p05-d9-top-offset-consumer-trace-v1',superseded=SUPERSEDED,
                          preserved_failed_literal=FAILED,literal_audit=LA,prime=P,rows=rows,
                          archived_inventory_ids=n,bands=nb,changed=changed,
                          historical_zero_support_terms=0,historically_tested=10,
                          historical_zero_reads_rechecked=3,false_nonzeros=7,
                          false_rank_gains=2,early_stop_left_unread_bands=106,
                          left_raw_dots_unchanged=True,examples=examples,
                          old_unit=5055,unchanged_selected_crosses=400,unchanged_literal_weyl_gains=2),
                     indent=2,sort_keys=True))


if __name__=='__main__':
    main()
