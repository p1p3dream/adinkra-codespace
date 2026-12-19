#!/usr/bin/env python3
"""Inventory the unread final-axis directions and price a scalar control/test."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from pathlib import Path
from time import monotonic
import json

import numpy as np

from p05_full32_metric_d9_final80_full31100 import A,N,P,Q,PRE,KEYS,Dual,compress,fixed_q77,fold,graph,inputs
from p05_full32_metric_b8_traceless_block import unpack,weight_multiplicity


def main():
    ap=ArgumentParser(description=__doc__)
    ap.add_argument('ledger',type=Path)
    ap.add_argument('dots',type=Path)
    ap.add_argument('out',type=Path)
    x=ap.parse_args()
    assert not x.out.exists()
    start=monotonic()
    r=A.load(x.ledger)
    d=A.load(x.dots)
    assert r['parent']==PRE and r['whole_left0_block_modular_zero']
    assert N.W.digest(x.dots)==r['dots_digest']
    dot={(i,j):c for i,j,c in d['dots']}
    assert len(dot)==len(d['dots'])==r['fused_progress']['nonzero_dots']
    l=r['literal_branch']
    assert l['compared_nonzero'] and l['root_path']
    assert l['literal_packet_dots']==[[j,dot.get((l['node'],j),0)] for j,_ in l['literal_packet_dots']]
    norm=r['normalization']['copy_normalization']['unit_norms']
    assert norm==[6750,2658,46389]
    assert [t['norm'] for t in r['readouts']]==norm
    assert all(t['id']==list(k) and t['numerator']==t['S']==0 for k,t in zip(KEYS,r['readouts'],strict=True))
    assert sum(r['meter'].values())==r['moves']==8700262<Q.CAP
    assert r['right_transpose']['sampled_literal_right_coefficients']==128
    a=Q.DOC/'p05_full32_metric_d9_genuine_final80_coverage_dual-20261203'
    f=a.with_suffix('.json')
    g=a.with_name(a.name+'-ledger.json')
    assert N.W.digest(f)==PRE
    cert=A.load(f)
    assert N.W.digest(g)==cert['ledger']
    old=A.load(g)
    cached={tuple(b['id']) for b in old['complete_raw_top_joins']}
    assert len(cached)==91
    tested={tuple(b['id']) for b in old['all_normalized_S_values']}
    tested.update(KEYS)
    tested.update(('two_form','31110',l,j,'full') for l in range(2) for j in range(4))
    _,q=fixed_q77()
    assert q['residual_functional']==r['functional']
    w=np.array(r['functional'],dtype=np.int64)
    assert r['unit79']*r['target_residue']%P==10444

    ids,piv,Tc,_=N.top_system()
    top_ix={k:i for i,k in enumerate(ids)}
    old_pivots=[ids[i] for i in piv]
    raw_top_ready=cached.intersection(old_pivots)
    ww,_=inputs()
    words=[ww[j] for j in range(42,80)]
    reader=Dual(words,w[None,:],lambda _:None,check_left=False).reader
    frame,*_=reader.high('scalar','21111')
    raw_active=Q.packets(frame,True,words)
    raw_radical=Q.packets(frame,False,words)
    pp={
      'active':fold(raw_active,w,0),
      'radical':fold(raw_radical,w,0),
      'full':fold(raw_active+raw_radical,w,0),
      'direct':fold(N.E.packets(frame,words),w,0),
    }
    support={k:sorted({t[2] for t in v}) for k,v in pp.items()}
    eligible={}
    file_sources={}
    archived_types=defaultdict(set)
    scalar_counts={}
    for typ,name in [('scalar','scalar_block'),('symmetric_traceless','traceless_block'),
                     ('two_form','two_form_pilot'),('weyl','curvature_pilot')]:
        p=Q.DOC/f'p05_full32_metric_b8_{name}-20261203.json'
        file_sources[p.name]=N.W.digest(p)
        a=A.load(p)
        iv=a['modular_top']['common_inventory'] if typ=='scalar' else a['inventory']
        for row in iv:
            h=tuple(row['highest_weight']);lab=''.join(map(str,h))
            left=row.get('left_multiplicity',row.get('exterior_multiplicity'))
            right=row.get('right_multiplicity',row.get('polynomial_spectator_multiplicity'))
            if not left or not right:
                continue
            if typ=='scalar':
                scalar_counts[lab]=(left,right)
            for mode in (('direct','active','radical') if typ=='scalar' else ('direct','full')):
                possible=[v for v in support[mode] if weight_multiplicity(h,v)]
                # Direct scalar repeat IDs use row-major flattening; the other
                # direct tuples preserve their underlying left/right labels.
                these=[(typ,lab,i*right+j) if typ=='scalar' and mode=='direct'
                       else (typ,lab,i,j) if mode=='direct'
                       else (typ,lab,i,j,mode) for i in range(left) for j in range(right)]
                seen=[t for t in these if t in cached or t in tested]
                unseen=[t for t in these if t not in cached and t not in tested]
                data=dict(type=typ,highest=lab,mode=mode,multiplicities=[left,right],
                          weight_supported=bool(possible),supported_packet_weights=len(possible),
                          complete_seen=seen,unread_ids=unseen)
                if mode=='direct':
                    # A live direct primitive is not automatically a usable
                    # independent final-axis column. Preserve its top status.
                    known=[t for t in unseen if t in top_ix]
                    def need(t):
                        return [old_pivots[j] for j in np.flatnonzero(Tc[:,top_ix[t]])]
                    data['unread_with_top_correction_archived']=known
                    data['unread_with_archived_top_not_fully_joinable']=[
                        dict(id=t,missing_pivots=[k for k in need(t) if k not in raw_top_ready])
                        for t in known if any(k not in raw_top_ready for k in need(t))]
                eligible[(typ,lab,mode)]=data

    # Actual sparse packet preflight, without an exterior descendant,
    # polynomial coefficient read, or right/left contraction.
    calc=[]
    for (_,lab,mode),v in eligible.items():
        if v['type']!='scalar' or not v['weight_supported'] or not v['unread_ids']:continue
        # These are the rank-42 normalized archived scalar highest frames.
        # Lower boost scalar types require distinct, unbound highest lifts.
        if lab not in N.Q.DATA['modular_top'].get('scalar_top_blocks_by_name',{}) and lab[0]!='2':
            continue
        h=tuple(map(int,lab))
        z, e=compress(pp[mode],h,emit=True,nrows=1)
        basis=[(0,i,i,dict(y),dict(ex[0]),()) for i,y,ex in e]
        pi=Q.FactoredPlan(frame,h,{a[2] for a in basis})
        gr=graph(pi,basis)
        calc.append(dict(mode=mode,highest=lab,ids=v['unread_ids'],
                         prep=sum(z['arithmetic_work']),weighted_exterior=z['multiplicity_weighted_entries_after'][0],
                         compressed_packets=len(basis),descendant_nodes=len(gr[1]),
                         cost_proxy=sum(z['arithmetic_work'])+z['multiplicity_weighted_entries_after'][0]))
    calc.sort(key=lambda a:a['cost_proxy'])
    test=calc[0]
    control=('scalar','22000',0) if test['mode']=='direct' else ('scalar','22000',0,0,'active')
    assert control in cached
    hm=tuple(map(int,control[1]))
    qc,ec=compress(pp[test['mode']],hm,emit=True,nrows=1)
    k0=[(0,i,i,dict(y),dict(ex[0]),()) for i,y,ex in ec]
    pc=Q.FactoredPlan(frame,hm,{a[2] for a in k0})
    ctl=dict(id=control,mode=test['mode'],expected_current_residue=0,
             prep=sum(qc['arithmetic_work']),weighted_exterior=qc['multiplicity_weighted_entries_after'][0],
             compressed_packets=len(k0),descendant_nodes=len(graph(pc,k0)[1]))
    data=list(eligible.values())
    totals=[]
    for typ,m in sorted({(v['type'],v['mode']) for v in data}):
        live=[v for v in data if v['type']==typ and v['mode']==m and v['weight_supported']]
        sums=dict(type=typ,mode=m,unread_weight_supported=sum(len(v['unread_ids']) for v in live),
                  seen_weight_supported=sum(len(v['complete_seen']) for v in live))
        if m=='direct':
            sums['unread_with_top_archived']=sum(len(v['unread_with_top_correction_archived']) for v in live)
            sums['unread_with_top_archived_and_joinable']=sums['unread_with_top_archived']-sum(
                len(v['unread_with_archived_top_not_fully_joinable']) for v in live)
        totals.append(sums)
    out=dict(schema='p05-d9-final80-unread-inventory-v1',prime=P,unit79=20923,target_residue=58748,
             fixed_span_augmented_unit=10444,cap=Q.CAP,inputs=file_sources,
             full31100_ledger=N.W.digest(x.ledger),full31100_dots=N.W.digest(x.dots),
             full31100_normalized=[0,0,0],full31100_native_norms=norm,full31100_moves=r['moves'],
             literal_branch_pairs=len(l['literal_packet_dots']),right_literal_coefficients=128,
             cached_ids=len(cached),outside_cache_finished_ids=len(tested-cached),
             individual_covered=len(cached|tested),inventory_scope='ambient pairings with actual packet-weight support; not independent image directions',
             basis_modes='scalar q0 h+ and q0 h- separately; tensor q0 h full only; direct top status retained',
             unbound_frames='ambient availability is not a verified highest representative at this prime',
             observed_packet_max_abs={k:dict(Counter(max(map(abs,unpack(t[2])))//2 for t in v)) for k,v in pp.items()},
             unread_inventory=data,counts=totals,scalar_archived_frame_preflights=calc,
             recommended_next=test,literal_control=ctl,cost_is_not_a_contraction_bound=True,
             no_candidate_launched=True,no_current_minor80=True,seconds=monotonic()-start)
    x.out.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')


if __name__=='__main__':
    main()
