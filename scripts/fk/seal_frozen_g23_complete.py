#!/usr/bin/env python3
"""Seal grade-23 ordinary null ranks only after every target multiplicity closes."""
import argparse
import hashlib
import json
from math import comb
from pathlib import Path

from run_g27_cartan_stonkbot import publish


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path)
    d=ap.parse_args().directory
    chain={}
    def read(name):
        raw=(d/name).read_bytes()
        chain[name]=hashlib.sha256(raw).hexdigest()
        return json.loads(raw)

    bound=read('frozen-null-g23-ordinary-rank-interval.json')
    assert bound['rank_exact']
    for n,h in bound['inputs'].items():
        read(n)
        assert chain[n]==h
    plan=read('frozen-null-g23-highest-weight-preflight.json')
    targets={tuple(q['doubled_highest_weight']):q for q in plan['blocks'] if
             sum(q['highest_weight_target_multiplicities'][k] for k in ('T_b','U'))}
    assert len(targets)==90
    batches=[read(f'frozen-null-g23-highest-literal-GPU-{s}.json') for s in ('first32','tail')]
    original={tuple(q['doubled_highest_weight']):q for x in batches for q in x['blocks']}
    assert len(original)==sum(len(x['blocks']) for x in batches)==len(targets)
    deficient={w for w,q in original.items() if q['joint_rank_lower_bound']<q['highest_weight_joint_target_ceiling']}
    assert len(deficient)==13
    repairs={}
    for part in ('first2','rest'):
        n=f'frozen-null-g23-lower-frame-{part}'
        baseline=read(n+'-baseline.json')
        stage=read(n+'-stage.json')
        X=read(n+'-GPU.json')
        assert X['inputs']==stage['inputs'] and X['inputs']['baseline']==chain[n+'-baseline.json']
        assert X['inputs']['capacity']==chain['frozen-null-g23-highest-weight-preflight.json']
        src={tuple(q['doubled_highest_weight']):q for q in stage['blocks']}
        old={tuple(q['doubled_highest_weight']):q for q in baseline['blocks']}
        assert len(src)==len(X['blocks'])
        for q in X['blocks']:
            w=tuple(q['doubled_highest_weight'])
            assert w in deficient and w not in repairs
            assert old[w]==original[w] and all(q[k]==v for k,v in src[w].items())
            assert q['literal_nT_annihilator_verified'] and q['added_Hminus1_columns']>0
            assert q['sampled_source_count']==old[w]['sampled_source_count']+q['added_Hminus1_columns']
            assert sum(p['rank'] for p in q['metric_pivot_replays'])==q['exact_nT_rows_checked_over_Fock_blocks']
            assert q['exact_nT_rows_checked_over_Fock_blocks']>0
            repairs[w]=q
    assert set(repairs)==deficient
    r=bound['full_preceding_metric_and_top_Cprime_rank_exact']
    for w,target in targets.items():
        q=repairs.get(w,original[w])
        assert q['all_simple_raising_residuals_verified'] and q['GPU_projector']['simple_raising_residual']==0
        assert q['GPU_rank']['prime']==257
        assert q['GPU_rank']['rank']==q['joint_rank_lower_bound']==target['highest_weight_joint_target_ceiling']
        dims=target['highest_weight_target_multiplicities']
        r+=target['irrep_dimension']*(dims['T_b']+dims['U'])
    assert r==bound['rank_lower_bound']==bound['rank_upper_bound']==plan['full_ordinary_curvature_rank_ceiling']==52473856

    # Source spinor-vector boost levels are 16,144,144,16, and the independent scale
    # is at boost zero. The vector gauge boost levels are 1,9,1 and inject at p != 0.
    f=256
    s=f*(16*comb(16,6)+144*comb(16,5)+144*comb(16,4)+16*comb(16,3)+comb(16,4))
    v=f*(comb(16,6)+9*comb(16,5)+comb(16,4))
    k=s-r
    out={'schema':'11d-frozen-null-full-grade23-exact-curvature-kernel-v1','grade':23,
         'minimal_active_Clifford_column':f,'full_frozen_source_dimension':s,
         'exact_curvature_rank':r,'curvature_kernel_dimension':k,'ordinary_vector_gauge_dimension':v,
         'curvature_kernel_mod_vector_gauge_dimension':k-v,'exact_matter_containing_highest_sectors':len(targets),
         'closed_by_literal_lower_frame':len(repairs),'inputs':chain,
         'scope':'One pinned nonzero null fibre, unchanged typed source and ordinary curvatures without either hook. No polynomial off-shell K.'}
    publish(d/'frozen-null-grade23-complete-ordinary-kernel.json',out)
    print(s,r,k,v,k-v)


if __name__=='__main__':
    main()
