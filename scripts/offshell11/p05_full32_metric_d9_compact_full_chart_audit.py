#!/usr/bin/env python3
"""Verify compact joint row basis and emit a reusable 104-slot coordinate ledger."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json

import numpy as np

import p05_full32_metric_d9_compact_full_chart as F
import p05_full32_metric_d9_compact_pair as K
from p05_full32_metric_b8_scalar_seal import determinant

A,W=F.A,F.O.W
P=F.P


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path)
    p.add_argument('orbit',type=Path)
    p.add_argument('gauge',type=Path)
    p.add_argument('ledger',type=Path)
    a=p.parse_args()
    raw=a.work/'receipt.json'
    r=A.load(raw)
    assert r['sealed_52']==F.SEALED and r['atlas']==F.ATLAS
    assert r['no_source_or_genuine_top_replay'] and r['all_old_rows_immutable']
    assert r['rows']==json.loads(json.dumps(F.rows(a.orbit,a.gauge,120)))
    k=K.dims()
    assert k['fixed_spectator_pair_rank']==r['upper']==104
    assert len(r['rows'])==172 and len(r['columns'])==111
    # Keep every highest pair ID and its exact good-reduction normalization.
    ids=[]
    moves=0
    for d in r['blocks']:
        h=tuple(d['h'])
        label=''.join(map(str,h))
        raw_high=a.work/(label+'-highest.json.gz')
        assert W.digest(raw_high)==d['highest_sha256']
        v=json.loads(gzip.decompress(raw_high.read_bytes()))
        assert len(v['E'])==len(d['left'])==d['E']['slice']-d['E']['rank']
        assert len(v['R'])==len(d['right'])==d['R']['slice']-d['R']['rank']
        assert d['E']['unit'] and d['R']['unit'] and not d.get('blocker')
        ids.extend(dict(highest=list(h),left=i,right=j)
                   for i in range(len(v['E'])) for j in range(len(v['R'])))
        assert d['moves']==sum(t['moves'] for t in d['left']+d['right'])<=15000000
        moves+=d['moves']
    assert ids==r['columns'] and moves==35482488
    t=np.array(r['cols_mod_prime'],dtype=np.int64).T
    assert t.shape==(172,111) and np.all((t>=0)&(t<P))
    c=F.select(t)
    assert c==r['rank_certificate']
    assert c['rows'][:52]==list(range(52)) and c['rank']==104 and c['unit']==47371
    M=t[np.ix_(c['rows'],c['cols'])]
    assert determinant(M,P)==47371
    Mi=F.Q.T.inverse(M)
    reduction=t[:,c['cols']]@Mi%P
    assert np.array_equal(reduction@t[c['rows'],:]%P,t)
    rows=[r['rows'][i] for i in c['rows']]
    cols=[ids[i] for i in c['cols']]
    known_zero=[i for i,w in enumerate(rows) if w['kind']=='quotient' and 5 not in w['word'][:6]]
    assert len(known_zero)==28 and sum(i>=52 for i in known_zero)==27
    view=dict(schema='p05-full-compact-104-evaluation-ledger-v1',
              prime=P,coordinate_row_ids=c['rows'],column_indices=c['cols'],
              coordinate_rows=rows,compact_columns=cols,
              square_mod_prime=M.tolist(),inverse_mod_prime=Mi.tolist(),
              sampled_row_ids=list(range(len(t))),sampled_reduction_mod_prime=reduction.tolist(),
              exact_target_structural_zero_coordinates=known_zero,
              prior_top_slice=[0,42],prior_genuine_quotient_slice=[42,52],
              new_quotient_slice=[52,104],note='Evaluation functionals form a characteristic-zero basis; the supplied inverse and sampled reduction coefficients are residues.')
    a.ledger.write_bytes(gzip.compress((json.dumps(view,sort_keys=True,separators=(',',':'))+'\n').encode(),mtime=0))
    print(json.dumps(dict(schema='p05-full-compact-104-basis-certificate-v1',upper=104,
                compact_rank=104,prime=P,unit=47371,sealed_rows_retained=52,
                new_rows=52,counts_by_kind={'top':42,'quotient':62},
                coordinate_row_ids=c['rows'],compact_column_ids=c['cols'],
                predeclared_pool_rows=len(t),compact_columns_evaluated=t.shape[1],
                sampled_rows_reduced=len(reduction),exact_structural_zero_new_target_slots=27,
                new_target_slots_not_read=25,compact_moves=moves,
                basis_input=W.digest(raw),coordinate_ledger=W.digest(a.ledger),sealed_52=F.SEALED,
                no_genuine_surjectivity_claim=True,no_source_or_genuine_top_replay=True),
                indent=2,sort_keys=True))


if __name__=='__main__':
    main()
