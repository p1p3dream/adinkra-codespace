#!/usr/bin/env python3
"""Combine literal grade-23 preceding, high-frame and highest-weight rank bounds."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from run_g27_cartan_stonkbot import publish


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path)
    ap.add_argument('--highest',nargs='*',type=Path,default=[])
    a=ap.parse_args()
    d=a.directory
    inputs={}
    def read(path):
        raw=path.read_bytes()
        inputs[path.name]=hashlib.sha256(raw).hexdigest()
        return json.loads(raw)
    S=read(d/'frozen-null-g23-preceding-sparse-stage.json')
    H=read(d/'frozen-null-g23-preceding-sparse-GPU.json')
    C=read(d/'frozen-null-g23-preceding-cokernel-closure.json')
    T=read(d/'frozen-null-g23-high-Tb-sparse-GPU.json')
    V=read(d/'frozen-null-g23-highest-weight-preflight.json')
    assert S['inputs']==H['inputs'] and S['grade']==V['source_grade']==23
    assert H['prime']==S['prime']==T['prime']==257
    assert len(S['blocks'])==len(H['blocks'])==47 and len(T['blocks'])==16
    assert [z['residue_matrix_sha256'] for z in S['blocks']]==[z['residue_matrix_sha256'] for z in H['blocks']]
    assert C['inputs']['preceding']==inputs['frozen-null-g23-preceding-sparse-GPU.json']
    head=C['whole_metric_and_Cprime_rank_lower_bound']
    assert C['rank_exact'] and head==91380*256
    hi=sum(z['rank_lower_bound'] for z in T['blocks'])*256
    hs=sum(z['target_rows'] for z in T['blocks'])*256
    assert (hi,hs)==(28560*256,52080*256)
    vr={tuple(x['doubled_highest_weight']):x for x in V['blocks']}
    cover={w for w,v in vr.items() if v['highest_weight_target_multiplicities']['T_b']+
           v['highest_weight_target_multiplicities']['U']}
    best={}
    for path in a.highest:
        X=read(path)
        assert X['source_grade']==23 and X['inputs']['capacity']==inputs['frozen-null-g23-highest-weight-preflight.json']
        for q in X['blocks']:
            w=tuple(q['doubled_highest_weight']); ref=vr[w]
            assert w in cover and q['all_simple_raising_residuals_verified']
            assert all(q[k]==ref[k] for k in ('irrep_dimension','highest_weight_target_multiplicities',
                                             'highest_weight_joint_target_ceiling'))
            r=int(q['joint_rank_lower_bound'])
            assert r<=ref['highest_weight_joint_target_ceiling']
            best[w]=max(best.get(w,0),r)
    def contributions(w,r):
        ref=vr[w]; dims=ref['highest_weight_target_multiplicities'];s=ref['irrep_dimension']
        return s*max(r-dims['head'],0),s*max(r-dims['head']-dims['T_b'],0)
    extra=[contributions(w,r) for w,r in best.items()]
    jm=sum(z[0] for z in extra); uj=sum(z[1] for z in extra)
    joint=head+max(hi+uj,jm)
    upper=V['full_ordinary_curvature_rank_ceiling']
    assert joint<=upper==52473856
    full=sum(r==vr[w]['highest_weight_joint_target_ceiling'] for w,r in best.items())
    wire=sum(x['wire_bytes'] for x in S['blocks'])
    dense=sum(2*x['projection_rows']*x['source_columns'] for x in S['blocks'])
    out={'schema':'11d-frozen-null-grade23-joint-ordinary-curvature-rank-interval-v1',
         'full_preceding_metric_and_top_Cprime_rank_exact':head,
         'literal_metric_rank_exact':87060*256,
         'high_frame_T_b_rank_lower_bound':hi,'T_b_ceiling':hs,
         'independent_U_rank_lower_bound_conditioned_on_all_preceding_rows':uj,
         'rank_lower_bound':joint,'independent_joint_matter_highest_weight_bound':jm,
         'rank_upper_bound':upper,'rank_exact':joint==upper,
         'highest_weight_matter_sectors_tested':len(best),'highest_weight_matter_sectors_at_ceiling':full,
         'highest_weight_matter_sectors_total':len(cover),'sparse_preceding_wire_bytes':wire,
         'corresponding_dense_uint16_bytes':dense,'inputs':inputs,
         'scope':'One pinned nonzero null fibre, minimal active column, ordinary curvatures on the unchanged frozen typed source; no off-shell gauge lift.'}
    publish(d/'frozen-null-g23-ordinary-rank-interval.json',out)
    print({k:v for k,v in out.items() if k!='inputs'})


if __name__=='__main__':
    main()
