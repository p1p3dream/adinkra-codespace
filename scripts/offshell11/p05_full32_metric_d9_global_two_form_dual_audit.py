#!/usr/bin/env python3
"""Audit the two-sided signed control, quotient, and incomplete closure."""
from argparse import ArgumentParser
from pathlib import Path
import json

import numpy as np

from p05_full32_metric_d9_global_two_form_dual import A,B,N,P,Q,CONTROL,SEAL,LIVE,Literal,projection_form
from p05_full32_metric_d9_fold_64_66 import Dual


def main():
    p=ArgumentParser(description=__doc__)
    for n in ('control','closure','out'):p.add_argument(n,type=Path)
    a=p.parse_args()
    assert not a.out.exists()
    v,s=map(A.load,(a.control,a.closure))
    assert s['unchanged_control_not_replayed']==N.W.digest(a.control)
    assert s['prior']==v['prior']==SEAL
    assert s['unit75']==v['unit75']==34532 and s['control']==v['control']==list(CONTROL)
    assert s['signed_controls']==v['signed_controls']
    assert [k['residue'] for k in s['signed_controls']]==[56144,0]
    assert s['control_norm']==v['control_norm']==46389
    assert s['control_right']['norm_inverse']==pow(46389,-1,P)
    used=s['transport_check_entries']+s['control_preparation']+s['control_right']['moves']+sum(
        x['left']['moves'] for x in s['signed_controls'])
    assert used==s['control_total_moves']<=Q.CAP and s['control_abstract_gram_work']<=Q.CAP
    assert s['checked_transport_packets']==15068 and s['observed_generators']==v['observed_generators']
    q=s['quotient_and_covariance']
    assert q==v['quotient_and_covariance'] and q['all_bivector_adjoints']
    assert {(x['simple_index'],x['sign']) for x in q['roots']}=={(i,sg) for i in range(5) for sg in (-1,1)}
    assert all(r['trace_matrix_identity'] and r['adjoint_scalar']%P for r in q['roots'])
    assert q['checked_full_trace_monomials']==30
    d=Dual([],np.empty((0,0),dtype=np.int64),lambda _:None,check_left=False)
    frame,l,h,nn=d.reader.high(*CONTROL[:2])
    assert projection_form(frame,h[2],B.S.weyl(frame,h[2]))==46389
    op=Literal(frame)
    byroot=[]
    for r in op.roots:
        count=0
        for k in [(0,0,4,16,3),(1,3,5,24,12),(15,16,16,23,30)]:
            m=0x03030303
            x=(m,k)
            for y,c in op.eval_rel(x,r).items():
                assert op.prec_rel(y,r).get(x,0)==c
                count+=1
            for y,c in op.prec_rel(x,r).items():
                assert op.eval_rel(y,r).get(x,0)==c
                count+=1
            j,c=op.br(k)
            assert op.br(j)==(k,c)
        assert count
        byroot.append(count)
    assert s['literal_transpose_checks']==860 and s['projected_trace_transpose_checks']>=24
    x=s['literal_seed']
    y=s['closure']
    assert x['raw_no_weyl_substitution'] and x['all_weight_zero'] and x['count']==78248
    assert y['known_weight_zero_rows']==x['count']+y['unobserved_weight_zero_rows']
    assert y['relation_columns']==y['incoming_root_columns']+y['incoming_trace_columns']
    assert y['known_weight_zero_rows']==y['processed_rows']+y['queue']
    assert y['known_weight_zero_rows']+y['relation_columns']>LIVE and 'live-entry cap' in y['blocker']
    assert y['counted_work']==sum(s['global_preparation']['arithmetic_work'])+sum(y['meter'].values())
    assert not y['support_closed'] and y['closure_only_no_relation_solve']
    out=dict(schema='p05-d9-global-two-form-dual-audit-v1',ledger=N.W.digest(a.closure),
             stored_control=N.W.digest(a.control),unit75=34532,prime=P,
             signed_control_residues=[56144,0],actual_control_norm=46389,
             signed_control_moves=used,checked_trace_root_covariances=10,
             extra_literal_transpose_terms_per_root=byroot,
             seed_rows=x['count'],unobserved_rows_reached=y['unobserved_weight_zero_rows'],
             incoming_root_columns=y['incoming_root_columns'],incoming_trace_columns=y['incoming_trace_columns'],
             revisited_or_pending_rows=y['queue'],counted_closure_work=y['counted_work'],
             blocker=y['blocker'],no_relation_solution_no_invariant_detector=True,
             channel_scope_only=True,no_characteristic_zero_or_full_image_conclusion=True)
    a.out.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    main()
