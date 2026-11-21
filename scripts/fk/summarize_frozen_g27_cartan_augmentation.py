#!/usr/bin/env python3
"""Merge literal low-frame rank improvements into the full grade-27 interval."""
import argparse
import hashlib
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish


def load(path):
    raw=path.read_bytes()
    return json.loads(raw),hashlib.sha256(raw).hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path)
    ap.add_argument('ranks',type=Path,nargs='+')
    a=ap.parse_args()
    base,orig=load(a.directory/'frozen-null-g27-Cartan-H3-all45-mod257.json')
    bpath=a.directory/'frozen-null-grade27-ordinary-rank-bounds.json'
    bounds,_=load(bpath)
    deficient={tuple(q['doubled_weight']):q for q in base['blocks'] if q['rank_lower_bound']<q['target_rows']}
    assert len(deficient)==13
    hashes={}
    combined={}
    for path in a.ranks:
        evidence,h=load(path)
        assert evidence['inputs']['H3_rank']==orig
        hashes[path.name]=h
        for q in evidence['blocks']:
            w=tuple(q['doubled_weight'])
            old=deficient[w]
            assert q['orbit']==old['orbit']
            assert q['old_H3_joint_rank_at_mod257']==old['rank_lower_bound']
            assert q['old_H3_target_rows']==old['target_rows']
            fixed=q['exact_metric_and_Cprime_rows']+q['outside_H3_T_b_rows']
            assert q['target_rows']==old['target_rows']+fixed
            old_lower=old['rank_lower_bound']+fixed
            assert 0<=q['rank_lower_bound']<=q['target_rows']
            ent={'weight':w,'orbit':q['orbit'],'prime':evidence['prime'],
                 'separately_certified_lower_bound':old_lower,
                 'augmented_matrix_rank_lower_bound':q['rank_lower_bound'],
                 'improvement':max(0,q['rank_lower_bound']-old_lower),
                 'target_ceiling':q['target_rows'],
                 'matrix_sha256':q['residue_matrix_sha256']}
            if w not in combined or ent['improvement']>combined[w]['improvement']:
                combined[w]=ent
    improvement=sum(x['improvement']*x['orbit'] for x in combined.values())
    remaining=base['rank_ceiling']-base['rank_lower_bound']-improvement
    assert 0<=remaining<=2560
    ub=bounds['joint_curvature_rank_bounds']['upper']
    expected=bounds['exact_metric_rank']+bounds['algebraic_matter_rank_at_fixed_metric']+base['U_rank_under_T_b_constraint_lower_bound']
    assert ub-expected==2560
    evidence={'schema':'11d-frozen-null-grade27-joined-frame-rank-certificate-v1',
              'high_frame_certificate_sha256':orig,'augmented_device_evidence':hashes,
              'deficient_weight_sectors_total':len(deficient),
              'deficient_weight_sectors_tested':len(combined),'products':list(combined.values()),
              'new_rank_gain':improvement,'rank_lower_bound':expected+improvement,'rank_upper_bound':ub,
              'rank_exact':remaining==0,'remaining_gap':remaining,
              'scope':'Ordinary curvature on the pinned nonzero null fibre at source grade 27, one minimal active column. No assertion of off-shell F,K existence.'}
    dest=a.directory/'frozen-null-grade27-augmented-ordinary-ranks.json'
    publish(dest,evidence)
    if expected+improvement>=bounds['joint_curvature_rank_bounds']['lower']:
        bounds['inputs']['whole_Cartan_H1_H3_augmented']=load(dest)[1]
        bounds['U_rank_at_fixed_metric_and_algebraic_matter_lower_bound']=base['U_rank_under_T_b_constraint_lower_bound']+improvement
        bounds['joint_curvature_rank_bounds']['lower']=expected+improvement
        bounds['remaining_rank_gap']=remaining
        bounds['exact_joint_curvature_rank']=remaining==0
        publish(bpath,bounds)
    print({k:v for k,v in evidence.items() if k not in ('products','augmented_device_evidence')})


if __name__=='__main__':
    main()
