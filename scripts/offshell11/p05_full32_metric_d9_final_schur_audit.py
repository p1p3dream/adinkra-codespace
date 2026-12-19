#!/usr/bin/env python3
"""Replay the 52-row unit arithmetic without source or top contractions."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json

import numpy as np

import p05_full32_metric_d9_nongauge_schur as N

A,W,P=N.A,N.W,N.P


def main():
    p=ArgumentParser(description=__doc__)
    for key in ('orbit','gauge','direct','two_form','alternate'):
        p.add_argument(key,type=Path)
    a=p.parse_args()
    words,weights,old=N.row_system(a.orbit,a.gauge)
    assert old['ratio']==3813 and old['old_unit']==50786
    ids,piv,tc,top=N.top_system()
    attempts=[]
    corrections=set()
    for f in (a.direct,a.two_form):
        d=A.load(f)
        assert d['old_top_sha256']==top and d['final_coefficients']==weights.tolist()
        assert d['words']==list(map(list,words)) and d['top_pivot_unit']==8949
        assert len(d['attempts'])>0 and not d['source_replayed'] and not d['old_top_replayed']
        for t in d['attempts']:
            i=ids.index(tuple(t['id']))
            assert i not in piv and tuple(t['id']) not in attempts
            attempts.append(tuple(t['id']))
            assert t['top_support']==[[list(ids[piv[j]]),int(tc[j,i])] for j in np.flatnonzero(tc[:,i])]
            z=t['pivot_reads']
            assert [c for _,c in z]==[c for _,c in t['top_support']]
            for (new,c),(key,_) in zip(z,t['top_support'],strict=True):
                k=new['id'] if key[0]!='scalar' else new['id'][:3]
                assert key==k
                corrections.add(tuple(key))
            assert (t['direct']['value']-sum(r['value']*c for r,c in z))%P==t['final_schur']==0
    assert len(attempts)==21
    x=A.load(a.alternate)
    assert x['words']==list(map(list,words)) and x['final_coefficients']==weights.tolist()
    assert x['prior_unit']==50786 and x['old_source_and_top_replayed'] is False
    r,s=x['reads']
    assert r['type']=='q0h_active_scalar' and r['h']==[2,2,0,0,0] and r['value']==0
    assert s['type']=='q0h_full_weyl' and s['h']==[4,0,0,0,0]
    k=A.load(N.Q.DOC/'p05_full32_metric_b8_curvature_pilot-20261203.json')['highest']
    assert s['left_sha256']==k['E']['output_sha256'] and s['right_sha256']==k['R']['output_sha256']
    val=s['value']
    assert val==42653 and s['right']['norm_inverse']==25716 and s['total_moves']<=15000000
    unit=50786*val%P
    assert unit==50998==x['joint_unit'] and x['rank_lower']==52

    atlas=N.Q.DOC/'p05_full32_metric_d9_momentum_orbits-20261203-atlas.json.gz'
    assert W.digest(atlas)=='ec04795719fe89d6cfc2c70ca1023a2956cdb527d7d36f5749783d44afc8c752'
    b=next(r for r in json.loads(gzip.decompress(atlas.read_bytes()))['blocks']
           if r['representative']==[0,1,2,3,5,6])
    live={tuple(v['pair']):v['rows'] for v in b['orbits'] if v['labels']=='unjoined'}
    remaining=[(24,29),(24,31),(26,29)]
    added=sum(live[v] for v in remaining)
    assert added==48 and len(remaining)==3
    print(json.dumps(dict(schema='p05-d9-genuine-final-Schur-common-52-v1',prior_unit=50786,
              final_coefficients=weights.tolist(),ratio=3813,confirmed_direct_nonpivot_zeros=len(attempts),
              distinct_cached_top_corrections=len(corrections),unit_generator='q0 h B8 Weyl 40000 (0,0)',
              genuine_final_schur=val,common_rank_lower=52,common_unit=unit,
              fixed_compact_upper=104,additional_literal_rows=added,
              unjoined_after=dict(orbits=4628-3,rows=90933-added),
              direct_residue_transcripts=[W.digest(a.direct),W.digest(a.two_form)],
              fresh_gauge_transcript=W.digest(a.alternate),no_source_or_top_replay=True),
              indent=2,sort_keys=True))


if __name__=='__main__':
    main()
