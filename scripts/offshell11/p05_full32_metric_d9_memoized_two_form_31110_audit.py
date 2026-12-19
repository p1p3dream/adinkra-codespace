#!/usr/bin/env python3
"""Audit the whole-mask cache and incomplete two-left forecast."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_memoized_two_form_31110 import (
    A,N,P,Q,F,ID,OLD,OLD_AUD,LIVE,REC)
from p05_full32_metric_d9_quotient_56 import Reader


def main():
    p=ArgumentParser(description=__doc__)
    for n in ('ledger','spool','out'):p.add_argument(n,type=Path)
    args=p.parse_args()
    assert not args.out.exists()
    a=A.load(args.ledger)
    assert a['parent']==OLD_AUD and a['unread_pair_count']==8
    assert a['retained_unit']==34532 and a['untouched_global_and_older_sectors']
    d=Q.DOC/'p05_full32_metric_d9_genuine_two_form_sector_dual-20261203-ledger.json'
    assert N.W.digest(d)==OLD
    x=A.load(d)['profiles'][0]
    m=a['memoized_masks'];t=a['meter']
    assert m['mask_nodes']==x['planned_paths']==764
    assert m['logical_mask_entries']==x['mask']['logical_entries']
    assert m['whole_preimage_keys']+m['whole_preimage_hits']==t['whole_preimage_cache_probes']==763
    assert t['retained_signed_edge_spool_entries']*REC.size==args.spool.stat().st_size
    assert m['peak_cache_and_masks']<=LIVE
    assert a['total_charged']==a['preparation']+sum(t.values())==Q.CAP+2
    planned=[x for x in t if x.startswith('forecast_') or x=='retained_signed_edge_spool_entries']
    assert a['moves_after_masks']==a['preparation']+sum(v for k,v in t.items() if k not in planned)
    assert 'forecast_exterior_transition_tests' in a['blocker']
    assert 'selected_left' not in a and 'natural_unit76' not in a
    g=m['literal_cached_edge']
    f,_,_,_=Reader([]).high(F,ID[1])
    k=g['root_index'];rt=f.F.down[k]
    assert Q.B.B.ext_act(g['parent'],rt).get(g['child'])==g['literal_signed_coeff']==g['transpose_signed_coeff']
    tr=[[] for _ in range(32)]
    for i,row in enumerate(rt):
        for j,c in row:tr[j].append((i,c))
    assert Q.B.B.ext_act(g['child'],tr).get(g['parent'])==g['literal_signed_coeff']
    counts=Counter()
    with args.spool.open('rb') as f:
        while data:=f.read(REC.size*100_000):
            assert len(data)%REC.size==0
            counts.update(data[REC.size-1::REC.size])
    assert set(counts)<={1,2,3} and sum(counts.values())==t['retained_signed_edge_spool_entries']
    out=dict(schema='p05-d9-memoized-two-form-31110-audit-v1',ledger=N.W.digest(args.ledger),
             retained_unit=34532,old_mask_moves=x['total_preflight'],new_mask_moves=a['moves_after_masks'],
             saved_mask_moves=x['total_preflight']-a['moves_after_masks'],
             whole_preimage_keys=m['whole_preimage_keys'],whole_preimage_hits=m['whole_preimage_hits'],
             signed_preimage_checked=True,physical_peak_for_cache_and_masks=m['peak_cache_and_masks'],
             partial_union_forecast_edges=sum(counts.values()),partial_edges_left0=counts[1]+counts[3],
             partial_edges_left1=counts[2]+counts[3],partial_edges_shared=counts[3],
             spool_bytes=args.spool.stat().st_size,spool_sha256=N.W.digest(args.spool),
             blocker=a['blocker'],no_feasibility_decision_for_either_left=True,
             completed_pairs=0,unread_pairs=8,no_76_minor=True)
    args.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
