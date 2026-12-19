#!/usr/bin/env python3
"""Bind the complete classified quadratic PBW30 target to verified exact lifts."""
import argparse
from pathlib import Path

from run_frozen_flat_top_leading import load, put, sh


def run(target, scalar, small, large, out):
    c=load(target)
    assert c['PBW_degree']==30 and c['momentum_degree']==2
    classes={tuple(z['highest_weight']):z for z in c['decomposition'] if z['strict_multiplicity']}
    assert list(sorted(classes))==[(0,0,0,0,0),(4,4,4,0,0),(4,4,4,2,0)]
    assert all(z['strict_multiplicity']==len(z['null_component_generators'])==1 for z in classes.values())
    a=load(scalar)
    assert a['complete_literal_layout'] and a['all_residuals_zero'] and a['rows']==27624
    covered=[dict(doubled_highest_weight=[0]*5,dimension=1,exact_literal_rows=27624,receipt_sha256=sh(scalar))]
    for w in (small,large):
        L=w/'anchor-layout.json'; a=load(L); W=tuple(a['highest_weight'])
        assert W in classes and a['classification_sha256']==sh(target)
        chosen=classes[W]
        dim=chosen['irrep_dimension']
        assert dim==a['donor_dimension'] and dim in (7865,23595)
        assert a['donor_highest_vector']==chosen['null_component_generators'][0]
        # The root powers are the full cyclic presentation, not a
        # truncation valid only on the reference null fibre.
        expected=[1+(W[i]-W[i+1])//2 for i in range(4)]+[1+W[4]]
        assert a['donor_lower_powers']==expected
        ro=w/'rational-roots.json'; s=load(ro); assert s['all_signed_roots_verified']
        assert s['earlier_exact_source_verified']
        fd=w/'literal-factored-exact.json'; d=load(fd)
        f=w/'full-weight.candidate.json.gz'
        assert d['root_receipt_sha256']==sh(ro) and s['candidate_sha256']==d['candidate_sha256']==sh(f)
        assert d['characteristic_zero_lift_verified'] and d['literal_nonzero_residual_rows']==0
        assert d['nonzero_normalization_rows']>0
        assert d['literal_stage_sha256']==sh(w/'band-stage.json')
        assert load(w/'band-stage.json')['anchor_sha256']==sh(L)
        rhs=load(w/'donor-row-replay.json')
        assert rhs['literal_stage_sha256']==d['literal_stage_sha256'] and rhs['all_rows_and_donor_values_match']
        assert d['typed_total_rows']==a['A3_rows']+a['metric_rows']
        covered.append(dict(doubled_highest_weight=W,dimension=dim,exact_literal_rows=d['typed_total_rows'],
            recipient_exact_rows=d['weighted_literal_A3_rows']+d['weighted_literal_metric_rows'],
            typed_zero_rows=d['typed_total_rows']-d['weighted_literal_A3_rows']-d['weighted_literal_metric_rows'],
            literal_receipt_sha256=sh(fd),signed_root_receipt_sha256=sh(ro),candidate_sha256=sh(f),
            normalized_donor_replay_sha256=sh(w/'donor-row-replay.json')))
    n=sum(x['dimension'] for x in covered)
    assert n==c['strict_quadratic_dimension']==31461
    put(out,dict(characteristic='zero',PBW_degree=30,momentum_degree=2,target_and_image_dimension=n,
        target_classification_sha256=sh(target),lifts=covered,
        scope='Pure quadratic strict flat source image on the reduced polynomial null shell, with zero ordinary Riemann. Not an independent off-shell gauge arrow.'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('target','scalar','small','large','out'):p.add_argument(k,type=Path)
    run(**vars(p.parse_args()))
