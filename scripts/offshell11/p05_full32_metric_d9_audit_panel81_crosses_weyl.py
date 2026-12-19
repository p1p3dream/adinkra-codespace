#!/usr/bin/env python3
"""Audit the remaining 31111 axes and the independently bound Weyl pilot."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel81_31111_crosses import A,N,P,Q,J,CAR81,PRE,load
from p05_full32_metric_d9_panel81_weyl41000 import IDS,OLD


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('crosses',type=Path)
    ap.add_argument('weyl',type=Path)
    ap.add_argument('--binding-dir',type=Path)
    x=ap.parse_args()
    c,w=map(A.load,(x.crosses,x.weyl))
    assert c['parent']==PRE and c['carry']==CAR81
    assert c['old_row82_preserved_without_replay'] and c['current_axes']==[81,83]
    assert w['crosses']==N.W.digest(x.crosses) and w['carry']==CAR81
    _,_,_,W,rho,raw,pivs,G,K0,_=load()
    assert c['residual']==rho.tolist()
    circ={tuple(k):{82:0} for k in c['ids']}
    assert len(circ)==10
    meters={}
    for j,z in c['axis_results'].items():
        row=int(j);assert row in (81,83)
        a=next(u for u in c['axis_preflights'] if u['row']==row)
        assert a['preparation']+sum(z['meter'].values())==z['charged']<=Q.CAP
        meters[j]=z['charged']
        if z.get('empty_root_intersection'):
            assert len(z['root_intersections']) and not any(z['root_intersections'])
            assert z['skipped_right'] and all(x['value']==0 and x['structural'] for x in z['new_columns'])
        if z.get('empty_dot_table'):
            assert z['skipped_right'] and z['fused_progress']['completed'] and not z['fused_progress']['nonzero_dots']
        if 'literal_branch' in z:
            f=x.crosses.with_name(x.crosses.stem+f'-row{row}-dots.json')
            assert N.W.digest(f)==z['literal_dot_table']
            d0={(a,b):c0 for a,b,c0 in A.load(f)}
            l=z['literal_branch']
            assert all(d0.get((l['node'],j),0)==v for j,v in l['literal_packet_dots'])
        for v in z['new_columns']:
            key=tuple(v['id'])
            assert row not in circ[key]
            circ[key][row]=v['value']
    complete=[k for k,d in circ.items() if len(d)==3]
    C=np.array([[circ[k][r] for k in complete] for r in (81,82,83)],dtype=np.int64)
    assert C.tolist()==c['natural_columns'] and Q.B.minor(C)['rank']==c['rank']
    assert not C[1].any()
    audit=dict(schema='p05-d9-panel81-crosses-weyl-audit-v1',parent=PRE,carry=CAR81,prime=P,natural_unit81=16507,
               residual=rho.tolist(),crosses=N.W.digest(x.crosses),shared_left=True,compare_outgoing_masks=c['outgoing_masks_equal'],
               axis_root_intersections={i:z.get('root_intersections') for i,z in c['axis_results'].items()},
               axis_transactions=meters,tensor_columns=[dict(id=k,natural=C[:,j].tolist()) for j,k in enumerate(complete)],
               tensor_rank=c['rank'],tensor_blockers={i:z['blocker'] for i,z in c['axis_results'].items() if 'blocker' in z},
               weyl=N.W.digest(x.weyl),weyl_blocker=w.get('blocker'))
    if 'right_highest' in w:
        b=w['right_highest']
        assert b['weight_size']==3912 and b['rank']==3910 and b['highest_multiplicity']==2 and b['minor']
        if x.binding_dir:
            t=x.binding_dir/'41000'
            assert N.W.digest(t/'R-highest.in')==b['input_sha256']
            assert N.W.digest(t/'R-highest.out')==b['output_sha256']
        audit['weyl_right_highest']=b
    if 'native_right_norms' in w:
        assert w['right_trace_and_raises_zero'] and w['literal_left_raises_zero']
        assert all(w['native_right_norms'])
        assert w['native_right_norms']==w['normalization']['unit_pivots']
        audit['weyl_norm_units']=w['native_right_norms']
    assert tuple(w['archived_weyl_literal_control']['id'])==OLD
    assert not (W[1]@np.array(raw[OLD],dtype=np.int64)%P)
    if 'charged' in w:
        assert w['preparation']+sum(w['meter'].values())==w['charged']<=Q.CAP
        audit['weyl_transaction']=w['charged']
    if w['new_slots']:
        assert len(w['new_slots'])==2 and [tuple(t['id']) for t in w['new_slots']]==IDS
        assert [t['native_norm'] for t in w['new_slots']]==w['native_right_norms']
        if w.get('empty_root_intersection'):
            assert w['root_intersection_counts'] and not any(w['root_intersection_counts'])
        elif not w.get('empty_dot_table'):
            fd=x.weyl.with_name(x.weyl.stem+'-dots.json')
            assert N.W.digest(fd)==w['literal_dot_table']
            db={(i,j):v for i,j,v in A.load(fd)}
            lc=w['literal_control']
            assert lc['compared_nonzero'] and all(db.get((lc['node'],j),0)==v for j,v in lc['literal_packet_dots'])
            audit['weyl_literal_dot_control']=lc
        audit['actual_weyl_row82']=w['new_slots']
    if 'natural_singleton_gain' in w:
        z=w['natural_singleton_gain']
        assert z['unit']==16507*z['value']%P and z['modular_coefficient']*z['value']%P==rho[1]
        audit['weyl_natural_singleton_gain']=z
        audit['certified_rows']=list(range(81))+[82]
        if len(w['new_slots'])==2 and z['id']==w['new_slots'][0]['id']:
            v=w['new_slots'][1]['value']*pow(z['value'],-1,P)%P
            assert (w['new_slots'][1]['value']-v*z['value'])%P==0
            audit['weyl_second_minus_first_scale_at_row82']=v
        if c['rank']==2:
            minor=Q.B.minor(C)
            k=minor['cols']
            # Unknown Weyl entries on rows 81/83 do not affect this
            # determinant, since both tensor columns have zero row 82.
            det=-int(z['value'])*J.determinant(C[np.ix_([0,2],k)],P)%P
            assert det
            audit['joint_natural_84_minor']=dict(ids=[complete[j] for j in k]+[z['id']],
                                              reduced_det=det,unit=16507*det%P)
    print(json.dumps(audit,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
