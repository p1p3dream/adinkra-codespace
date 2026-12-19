#!/usr/bin/env python3
"""Audit the conditional compact-right cut and resulting 76-minor, if present."""
from argparse import ArgumentParser
from pathlib import Path
import json

from p05_full32_metric_d9_single_transverse75 import (
    A,N,P,Q,fixed,ENTRY,U75,Y,C0)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('before',type=Path)
    p.add_argument('actual',type=Path)
    p.add_argument('out',type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    b,s=map(A.load,(a.before,a.actual))
    assert s['first']==N.W.digest(a.before) and s['before_unit']==b['retained_unit']==U75
    _,_,pre=fixed()
    assert s['compressed_input_hash']==pre['compressed_packet_digest']
    assert 'initial_Tc_blocker' in b and s['no_other_crosses_evaluated']
    out=dict(schema='p05-d9-transverse75-boost-cut-audit-v1',ledger=N.W.digest(a.actual),before=s['first'],
             retained_unit=U75,no_individual_crosses_inferred=True)
    if 'right' in s:
        p0,r=s['preparation'],s['right']
        assert p0['compression']['compressed_packet_digest']==pre['compressed_packet_digest']
        assert p0['pre_moves']==sum(p0['compression']['arithmetic_work'])+p0['combine_moves']
        assert r['packet_dual_checks']==p0['packet_count']
        assert r['vec_invariance_checks']==220 and r['spin_band_checks']==128
        assert r['norm_inverse']==52642 and r['full_nodes']+r['clipped_suffix_nodes']==r['paths']
        assert r['peak']<=2_000_000
        assert r['cuts']>0 or 'blocker' in s
        assert p0['pre_moves']+r['moves']<=Q.CAP
        out.update(pre_moves=p0['pre_moves'],right_moves=r['moves'],clipped_suffix_nodes=r['clipped_suffix_nodes'])
    if 'blocker' in s:
        out['blocker']=s['blocker']
    else:
        v=s['T_of_31111']
        a0=(Y-C0*v)%P
        assert s['remaining_modular_target']==a0
        assert s['total_moves']==out['pre_moves']+out['right_moves']+s['left']['moves']<=Q.CAP
        assert s['abstract_gram_work']<=Q.CAP
        assert s['left']['peak']<=2_000_000
        out.update(T_of_31111=v,remaining_modular_target=a0,total_moves=s['total_moves'])
        cards=[]
        for r in b['attempts']:
            if 'T' not in r or 'q72' not in r:continue
            t=r['T']['corrected'];u=r['q72']['corrected']
            l=(t-u*v*pow(ENTRY,-1,P))%P
            cards.append(dict(id=r['id'],T=t,q72=u,L=l))
        assert cards==s['available_columns']
        lead=next((r for r in cards if r['L']),None)
        if lead:
            assert s['pivot']==lead['id'] and s['projected_pivot']==lead['L']
            assert s['unit76']==U75*lead['L']%P and s['certified_rows']==list(range(76))
            assert s['this_modular_coefficient']==a0*pow(lead['L'],-1,P)%P
            out.update(unit76=s['unit76'],pivot=lead['id'],quotient_pivot=lead['L'])
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
