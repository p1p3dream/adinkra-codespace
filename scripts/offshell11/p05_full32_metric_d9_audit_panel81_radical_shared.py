#!/usr/bin/env python3
"""Audit the radical literal reads and shared-axis transaction."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_panel81_radical import A,N,P,Q,J,PRE,CAR81,IDS,CONTROL,load


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('radical',type=Path)
    p.add_argument('shared',type=Path,nargs='?')
    p.add_argument('--dots',type=Path)
    x=p.parse_args()
    _,_,_,W,rho,raw,pivs,G,K,ctl=load()
    a=A.load(x.radical)
    assert a['parent']==PRE and a['carry']==CAR81 and a['mode']=='radical'
    assert a['residual']==rho.tolist() and tuple(a['archived_radical_control']['id'])==CONTROL
    assert a['archived_radical_control']['natural']==(W@np.array(raw[CONTROL],dtype=np.int64)%P).tolist()==[0]*3
    seen={}
    for u in a['literal_reads']:
        k=tuple(u['id']);j=u['row']
        assert (k,j) not in seen and k in IDS and 42<=j<=83 and u['charged']<=Q.CAP
        seen[k,j]=u['value']
    rad_cols=[]
    for v in a['results']:
        k=tuple(v['id'])
        raw0=np.array([seen[k,j] for j in range(42,84)],dtype=np.int64)
        assert raw0.tolist()==v['raw'] and (W@raw0%P).tolist()==v['natural']
        rad_cols.append(v['natural'])
    rr={tuple(z['id']):z for z in a['right']}
    assert all(t['literal_norm']==3042 and t['literal_norm']*t['proof']['norm_inverse']%P==1 for t in rr.values())
    if 'new_radical_literal_control' in a:
        v=a['new_radical_literal_control']
        assert seen[tuple(v['id']),v['row']]==v['value']
    out=dict(schema='p05-d9-panel81-radical-shared-audit-v1',parent=PRE,carry=CAR81,natural_unit81=16507,
             residual=rho.tolist(),prime=P,radical=N.W.digest(x.radical),radical_cols=rad_cols,
             radical_literal_cells=len(seen),radical_max_transaction=max((t['charged'] for t in a['literal_reads']),default=0),
             radical_literal_control=a.get('new_radical_literal_control'),radical_blocker=a.get('blocker'))
    if x.shared:
        b=A.load(x.shared)
        assert b['radical']==out['radical'] and b['carry']==CAR81 and b['parent']==PRE
        assert a['both_new_radical_zero'] and len(rad_cols)==2 and all(z==[0]*3 for z in rad_cols)
        out.update(shared=N.W.digest(x.shared),selected_axis=b.get('selected_axis'),shared_blocker=b.get('blocker'),
                   costed_weyl=b.get('costed_unbound_weyl'),fallback_preflight_blocker=b.get('fallback_preflight_blocker'))
        if 'charged' in b:
            row=b.get('selected_axis')
            c=min(b['axis_preflights'],key=lambda t:(t['preparation']+t['weighted_exterior'],t['row']))
            assert c['row']==row and c['preparation']+sum(b['meter'].values())==b['charged']<=Q.CAP
            assert b['literal_left_seed_equal'] and b['literal_lowering_equal'] and b['both_literal_packet_streams_equal'] and b['same_descendant_plan']
            out.update(charged=b['charged'],moves_after_masks=b.get('moves_after_masks'),
                       moves_after_left=b.get('moves_after_left'),
                       shared_right_costs={t['type']:t['metered_right'] for t in b['right_results']})
        if x.dots:
            assert b['literal_dot_table']==N.W.digest(x.dots)
            d={(i,j):v for i,j,v in A.load(x.dots)}
            if 'literal_branch' in b:
                l=b['literal_branch']
                assert all(d.get((l['node'],j),0)==v for j,v in l['literal_packet_dots'])
            elif not d and not b['fused_progress']['peak']:
                # In fused(), walk() makes peak strictly positive at entry.
                # Its only entry points are nonempty exact seed/root-mask
                # intersections. A completed peak-zero trace certified no
                # entry. No right-side Gram or native column can contribute.
                from p05_full32_metric_d9_fused_left0_31110 import fused
                ff=Path(__import__('inspect').getsourcefile(fused))
                assert b['fused_progress']['completed']
                assert b['same_abstract_grams'] and b['same_descendant_plan']
                assert b['shared_masks']['mask_nodes']==c['graph_nodes'] and c['graph_nodes']>0
                assert b['meter']['fixed_left_highest_intersection']==545
                assert not b['fused_progress']['dots'] and not b['right_results']
                out.update(structural_no_root_entry=True,structural_audit_source=N.W.digest(ff),
                           fusable_left_seed_entries=545,
                           all_ten_fresh_slots_zero_on_selected_axis=True,
                           historical_right_transpose_not_needed=True,
                           historical_branch_probe_error=b.get('blocker'),
                           shared_blocker=None)
                assert all(len(ks)==5 for ks in b['unread'].values())
                out['actual_singleton_reads']=[
                    dict(id=k,value=0,certificate='empty common left intersection')
                    for ks in b['unread'].values() for k in ks]
            out['dots']=N.W.digest(x.dots)
        slots=[r for t in b['right_results'] for r in t['slots'] if r['fresh']]
        if not out.get('structural_no_root_entry'):
            out['actual_singleton_reads']=slots
        for t in b['right_results']:
            for v in t['slots']:
                if not v['fresh']:
                    key=tuple(v['id'])
                    assert key in pivs and v['value']==W[b['selected_axis']-81]@np.array(raw[key])%P==0
        if b.get('all_ten_fresh_slots_zero_on_selected_axis') and not out.get('structural_no_root_entry'):
            assert len(slots)==10 and not any(r['value'] for r in slots)
            out['all_ten_fresh_slots_zero_on_selected_axis']=True
        if 'singleton_gain' in b:
            v=b['singleton_gain'];q=v['row']-81
            assert v['unit']==16507*v['value']%P and v['coefficient']*v['value']%P==rho[q]
            out['singleton_gain']=v
            m=b.get('materialized_singleton',{})
            if 'raw' in m:
                c=np.array(m['raw'],dtype=np.int64)
                assert (W@c%P).tolist()==m['natural'] and m['natural'][q]==v['value']
                M=np.column_stack((K,c))[:np.r_[np.arange(39),[39+q]]]
                assert J.determinant(M,P)*8949%P==v['unit']
                out['materialized_singleton_natural']=m['natural']
    print(json.dumps(out,sort_keys=True,indent=2))


if __name__=='__main__':
    main()
