#!/usr/bin/env python3
"""Audit the two-form ledger coverage and arithmetic-cap accounting."""
from argparse import ArgumentParser
from pathlib import Path
import json

from p05_full32_metric_d9_two_form_block_dual import A,N,P,Q,F,alternative,ANCHOR,OPTIONS


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('ledger',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    z=A.load(a.ledger)
    x,xa=alternative()
    assert z['anchor']==ANCHOR and z['unit75']==xa['alternate_unit_75']==34532
    prior={tuple(s['id']):s['S'] for s in x['read_pair_scan']}
    exhausted=[dict(id=[F,'31100',0,j,'full'],S=prior[(F,'31100',0,j,'full')]) for j in range(3)]
    assert exhausted==z['exhausted_31100'] and all(r['S']==0 for r in exhausted)
    assert [r['highest'] for r in z['profiles']]==list(OPTIONS)
    for v in z['profiles']:
        name=v['highest']
        unread=[[F,name,i,j,'full'] for i in range(v['left_copies']) for j in range(v['right_copies'])
                if (F,name,i,j,'full') not in prior]
        assert unread==v['unread_ids']
        assert v['total_preflight']==v['packet_prep']+sum(v['preflight_meter'].values())
        if 'mask' in v:
            m=v['mask']
            assert m['left_paths']==v['planned_paths'] and m['peak_mask_entries']<=2_000_000
            assert Q.CAP-v['total_preflight']==v['remaining_after_masks']
    chosen=next(q for q in z['profiles'] if q['highest']==z['selected'])
    moved=chosen['packet_prep']+sum(z['metered'].values())
    assert moved==z['total_moves']==Q.CAP+1
    assert z['route_blocker']=="RuntimeError(('sector arithmetic cap', 'exterior_transition_candidates', 15000001, 15000000))"
    assert len(z['panels'])==1 and 'residues' not in z['panels'][0]
    assert 'natural_unit_76' not in z
    assert [r['entries'] for r in z['literal_highest_seed_checks']]==[340,792]
    D=z['native_norm_units']
    assert D==[13051,37000,47986,50510] and all(q%P for q in D)
    assert z['right_norm_gram']==[[q if i==j else 0 for j in range(len(D))] for i,q in enumerate(D)]
    out=dict(schema='p05-d9-two-form-sector-coverage-audit-v1',ledger=N.W.digest(a.ledger),prime=P,
             old_31100_completed=3,untested_31110=8,untested_32100=3,
             unchanged_natural_unit75=34532,selected=z['selected'],actual_new_S_reads=0,
             mask_cost_31110=chosen['total_preflight']-chosen['packet_prep'],
             mask_physical_peak_31110=chosen['mask']['peak_mask_entries'],
             route_blocker=z['route_blocker'],
             mask_blocker_32100=z['profiles'][1]['blocker'],
             highest_exterior_seeds_checked=2,verified_native_right_norms=D,
             no_full_image_exclusion=True)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
