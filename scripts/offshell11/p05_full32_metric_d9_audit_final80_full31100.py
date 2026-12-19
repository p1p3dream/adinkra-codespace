#!/usr/bin/env python3
"""Audit the final 31100 ledger and scalar successor plan without contractions."""
from argparse import ArgumentParser
from pathlib import Path
import json

from p05_full32_metric_d9_final80_full31100 import A,N,P,Q,PRE,KEYS,fixed_q77


def main():
    p=ArgumentParser(description=__doc__)
    for k in ('ledger','dots','inventory'):
        p.add_argument(k,type=Path)
    v=p.parse_args()
    a,d,i=map(A.load,(v.ledger,v.dots,v.inventory))
    dig=list(map(N.W.digest,(v.ledger,v.dots,v.inventory)))
    assert i['full31100_ledger']==dig[0] and i['full31100_dots']==a['dots_digest']==dig[1]
    assert [b['id'] for b in a['readouts']]==list(map(list,KEYS))
    assert [b['norm'] for b in a['readouts']]==[6750,2658,46389]
    assert [b['numerator']*pow(b['norm'],-1,P)%P for b in a['readouts']]==i['full31100_normalized']==[0]*3
    assert a['whole_left0_block_modular_zero'] and 'unit80' not in a
    assert a['moves']==sum(a['meter'].values())==8700262 < Q.CAP
    dots={(a0,b0):c for a0,b0,c in d['dots']}
    l=a['literal_branch']
    assert l['root_path']==[0] and l['compared_nonzero']
    assert all(dots.get((l['node'],b),0)==c for b,c in l['literal_packet_dots'])
    u,q=fixed_q77()
    assert u['final_schur_vector']==a['functional']
    assert u['retained_unit79']==20923 and u['residual_mod_prime']==58748
    assert u['retained_unit79']*u['residual_mod_prime']%P==10444
    assert i['individual_covered']==108 and i['no_candidate_launched']

    bas=Q.DOC/'p05_full32_metric_d9_genuine_final80_coverage_dual-20261203'
    f=bas.with_suffix('.json')
    g=bas.with_name(bas.name+'-ledger.json')
    assert N.W.digest(f)==PRE and N.W.digest(g)==A.load(f)['ledger']
    old=A.load(g)
    cache={tuple(t['id']):t for t in old['complete_raw_top_joins']}
    keys,piv,Tc,_=N.top_system()
    test=i['recommended_next']
    present=i['literal_control']
    assert test['ids']==[['scalar','21111',0],['scalar','21111',1]] and test['mode']=='direct'
    assert present['id']==['scalar','22000',0] and present['mode']=='direct'
    assert all(tuple(k) not in cache for k in test['ids'])
    states=[]
    for j,k in enumerate(test['ids']+[present['id']]):
        idx=keys.index(tuple(k))
        parts=[(keys[r],int(Tc[t,idx]),cache[keys[r]]['raw']) for t,r in enumerate(piv) if Tc[t,idx]]
        adjust=sum(b*c for _,b,c in parts)%P
        assert len(parts)==6
        assert adjust==[18822,46699,16170][j]
        states.append(dict(id=k,top_subtraction=adjust,fully_cached_top_terms=parts))
    assert cache[tuple(present['id'])]['raw']==states[-1]['top_subtraction']==16170
    assert cache[tuple(present['id'])]['corrected']==0
    assert [test[k] for k in ('prep','weighted_exterior','compressed_packets','descendant_nodes')]==[5714,5474,4,6]
    assert [present[k] for k in ('prep','weighted_exterior','compressed_packets','descendant_nodes')]==[3288,2030,2,2]
    s=dict(schema='p05-d9-final80-full31100-audit-v1',prime=P,unit79=20923,
           residual=58748,selected_span_augmented_unit=10444,contraction_moves=a['moves'],cap=Q.CAP,
           normalized_S=[0,0,0],target_slot_norm=2658,cached_controls_reproduced=[0,0],
           complete_final_axis_individual_ids=108,no_current_minor80=True,
           scope='full-quadric two-form 31100 left-0 block, zero only modulo 65521',
           next_scalar_plan=states,no_next_launch=True,ledger=dig[0],dots=dig[1],inventory=dig[2])
    print(json.dumps(s,indent=2,sort_keys=True))


if __name__=='__main__':
    main()
