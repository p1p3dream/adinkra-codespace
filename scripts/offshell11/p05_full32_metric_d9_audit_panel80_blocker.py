#!/usr/bin/env python3
"""Audit the capped 80..83 checkpoint without evaluating any chart columns."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_materialize_80 import A,B,J,N,P,Q,TARGET,inputs

CARRY='83ef1587a29a7999221acf6e1d095de0d08762cbdbc241790424b804ca09432f'
BLOCKED=('two_form','31100',0,2,'full')


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('carry',type=Path)
    ap.add_argument('panel',type=Path)
    v=ap.parse_args()
    assert N.W.digest(v.carry)==CARRY
    c=A.load(v.carry)['carried_basis']
    x=A.load(v.panel)
    assert x['parent']==CARRY and x['target_sha256']==TARGET and x['chart_sha256']==B.CHART
    assert (x['start'],x['stop'],x['old_unit'])==(80,84,27220)
    assert J.determinant(np.asarray(c['corrected_kernel_square'],dtype=np.int64),P)*8949%P==27220
    assert x['old_kernel_pivots']==c['kernel_pivots']
    assert not x['panel_passed_by_unit'] and not x['attempts'] and not x['weighted_groups']
    assert 'residual_after_old_witness' not in x and 'old_row_elimination' not in x
    raw={tuple(k):a for k,a in x['raw_cache']}
    old={tuple(k):a for k,a in c['raw_cache']}
    assert all(raw[k][:len(a)]==a for k,a in old.items())
    cells={}
    for t in x['literal_reads']:
        k=tuple(t['id'])
        for j,a in zip(t['rows'],t['values'],strict=True):
            assert (k,j) not in cells and 80<=j<84 and raw[k][j-42]==a
            cells[k,j]=a
    assert len(x['literal_reads'])==50 and len(cells)==128
    def split(keys,coeff):
        known,missing=[],[]
        for k,a in zip(map(tuple,keys),coeff,strict=True):
            if not a:continue
            vals=raw.get(k,[None]*42)[38:42]
            (known if all(t is not None for t in vals) else missing).append((k,a,vals))
        return known,missing
    K,Km=split(c['kernel_pivots'],c['kernel_coefficients'])
    T,Tm=split(x['old_top_pivots'],c['btop'])
    assert (len(K),len(Km),len(T),len(Tm))==(32,6,0,41)
    assert Km[0]==(BLOCKED,40265,[None]*4)
    partial=sum((a*np.asarray(v,dtype=np.int64) for _,a,v in K),start=np.zeros(4,dtype=np.int64))%P
    assert partial.tolist()==[45396,43029,35791,38915]
    _,yt=inputs()
    assert yt[80:84].tolist()==[0,1107,0,13059]
    blocker=x['blocker']
    assert blocker['stage']==['current kernel pivot',list(BLOCKED)]
    assert blocker['detail']=="RuntimeError(('compact left move cap', (3, 1, 1, 0, 0), 4055952, 4055951, 569))"
    assert Q.CAP==15000000
    result=dict(schema='p05-d9-panel80-initial-pivot-cap-audit-v1',prime=P,
      carry=CARRY,panel=N.W.digest(v.panel),retained_natural_unit80=27220,
      panel_rows=list(range(80,84)),target=yt[80:84].tolist(),
      committed_checkpoints=50,committed_literal_cells=128,completed_kernel_terms=32,
      completed_kernel_sum=partial.tolist(),pending_kernel_terms=Km,pending_top_terms=len(Tm),
      first_blocker=blocker,right_move_allowance_used=Q.CAP-4055951,
      left_moves_allowed=4055951,left_moves_at_stop=4055952,full_cap=Q.CAP,
      full_old_witness_available=False,actual_residual_available=False,no_candidates_started=True,
      panel_extension_established=False,seconds=x['seconds'],rss_bytes=x['rss_bytes'])
    print(json.dumps(result,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
