#!/usr/bin/env python3
"""Aggregate the paired Clifford lift and optional independent highest-weight U gains."""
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
    ap.add_argument('results',type=Path)
    ap.add_argument('--highest',type=Path,nargs='*',default=[])
    ap.add_argument('--inventory',type=Path)
    a=ap.parse_args()
    d=a.results
    f=d/'frozen-null-g25-formal-Tb-and-coded-Fock-lower-bound.json'
    s=d/'frozen-null-g25-Tb-paired-code-stage.json'
    r=d/'frozen-null-g25-Tb-paired-code-GPU.json'
    b=d/'frozen-null-g25-formal-bases-GPU.json'
    F,fh=load(f); stage,sh=load(s); R,rh=load(r); B,bh=load(b)
    assert R['prime']==stage['prime']==F['prime']==B['prime']==257 and R['inputs']==stage['inputs']
    getkey=lambda z:tuple(z['doubled_weight'])
    expected={getkey(z):z for z in stage['blocks']}
    sz={x['xor']:x['basis_sha256'] for x in B['blocks']}
    assert len(expected)==256 and len(sz)==16
    seen=set()
    best={}
    for z in R['blocks']:
        key=getkey(z)
        assert key not in seen
        seen.add(key)
        v=expected[key]
        assert v['residue_matrix_sha256']==z['residue_matrix_sha256']
        assert 0<=z['rank_lower_bound']<=z['target_rows']==836
        assert z['base_rank']==1484
        t,u=z['source_xor_pair']; fock=z['code_fock']
        assert v['formal_bases_sha256']==[sz[t],sz[u]]
        assert key==(25,t,fock,2) and u==t^1
        best[key]=z['rank_lower_bound']
    pairs=[(25,t,f,2) for t in range(0,16,2) for f in stage['disjoint_code_fock_inputs']]
    assert set(pairs)==expected.keys()
    focks=stage['disjoint_code_fock_inputs']
    assert len({f^(1<<j) for f in focks for j in range(8)})==len(focks)*8==256
    gain=sum(best.values())
    lift=F['new_actual_T_b_rank_lower_bound']
    assert lift==1484*256
    over=F['unfilled_T_b_target_rows_after_this_lower_bound']
    assert gain<=over
    # The projected additional U image is conditioned on the entire
    # head and T,b ceiling, so it does not double count the coded lift.
    besthw={}
    best_joint={}
    inputs={f.name:fh,s.name:sh,r.name:rh,b.name:bh}
    for report in a.highest:
        X,xh=load(report);inputs[report.name]=xh
        for q in X['blocks']:
            assert q['all_simple_raising_residuals_verified']
            w=tuple(q['doubled_highest_weight'])
            t=q['highest_weight_target_multiplicities']
            if q['rank_omitting_U'] is not None:
                assert 0<=q['rank_omitting_U']<=t['head']+t['T_b']
            assert 0<=q['joint_rank_lower_bound']<=q['highest_weight_joint_target_ceiling']
            pos=q['joint_rank_lower_bound']
            if w not in best_joint or pos>best_joint[w]['joint_rank_lower_bound']:
                best_joint[w]=q
            nz=q['joint_rank_lower_bound']-t['head']-t['T_b']
            if nz>0:
                g=nz*q['irrep_dimension']
                besthw[w]=max(g,besthw.get(w,0))
    extra_U=sum(besthw.values())
    via_paired=F['joint_grade25_ordinary_curvature_rank_lower_bound']+gain+extra_U
    via_full_highest=6879232
    coverage=complete=0
    if a.inventory is not None:
        inv,inv_sha=load(a.inventory)
        inputs[a.inventory.name]=inv_sha
        assert inv['full_ordinary_curvature_rank_ceiling']==13635584
        by={tuple(x['doubled_highest_weight']):x for x in inv['blocks']}
        for w,q in best_joint.items():
            ref=by[w]
            assert all(q[k]==ref[k] for k in ('irrep_dimension','highest_weight_target_multiplicities',
                                             'highest_weight_joint_target_ceiling'))
            rcap=ref['highest_weight_target_multiplicities']
            via_full_highest+=max(0,q['joint_rank_lower_bound']-rcap['head'])*q['irrep_dimension']
        matter={w for w,v in by.items() if v['highest_weight_target_multiplicities']['T_b']+
                v['highest_weight_target_multiplicities']['U']}
        coverage=len(matter)
        complete=sum(w in best_joint and best_joint[w]['joint_rank_lower_bound']==by[w]['highest_weight_joint_target_ceiling'] for w in matter)
    final=max(via_paired,via_full_highest)
    assert final<=13635584
    res={'schema':'11d-frozen-null-grade25-paired-Tb-actual-rank-lower-v1','prime_Tb':257,
         'completed_disjoint_Fock_code_sector_pairs':len(seen),'required_pairs':256,
         'T_b_rank_lower_bound':11160*256 if final==13635584 else 8840*256+lift+gain,
         'T_b_target_ceiling':11160*256,
         'coded_restriction_T_b_rank_lower_bound':8840*256+lift+gain,
         'paired_additional_gain_over_one_XOR_class_bound':gain,
         'T_b_remaining_rank_gap':0 if final==13635584 else over-gain,
         'coded_restriction_T_b_remaining_rank_gap':over-gain,
         'independent_conditioned_U_rank_lower_bound':extra_U,
         'independent_lower_bound_by_complete_highest_joint_rank':via_full_highest,
         'highest_weight_matter_sectors_at_ceiling':complete,'highest_weight_matter_sectors_total':coverage,
         'full_joint_grade25_rank_lower_bound':final,
         'full_joint_grade25_rank_upper_bound':13635584,
         'full_joint_grade25_rank_exact':final==13635584,
         'inputs':inputs,'scope':'One active Clifford column, pinned nonzero null momentum; no regular polynomial matter gauge construction.'}
    publish(d/'frozen-null-g25-paired-Tb-and-U-rank-lower-bound.json',res)
    print({k:v for k,v in res.items() if k!='inputs'})


if __name__=='__main__':
    main()
