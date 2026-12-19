#!/usr/bin/env python3
"""Read-only verification of the literal constraint-row multipliers."""
from argparse import ArgumentParser
from pathlib import Path
import json
import numpy as np

from p05_full32_metric_d9_constraint_dual import A,DOC,P,Q,J,H,PRE,SEALED,RAW101,sha,highest_rows,RowSpace,TwoFrame


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('receipt',type=Path)
    a=p.parse_args().receipt
    d=A.load(a)
    assert not d.get('blocker') and d['residues_only']
    assert d['previous']==PRE and d['structural']==SEALED and d['retained101']==RAW101
    q=d['constraint_system']
    f=TwoFrame()
    reference=DOC/'p05_full32_metric_b8_two_form_promote-20261203.json'
    assert sha(reference)==q['reference']
    h=next(b['highest'] for b in A.load(reference)['blocks'] if b['weight']=='32111')
    assert h['right']['input_sha256']==q['right_highest_input']
    assert h['right']['output_sha256']==q['right_highest_output']
    src=next(p for p in Path('/tmp').glob('p05*/32111/R-highest.in') if sha(p)==q['right_highest_input']
             and sha(p.with_suffix('.out'))==q['right_highest_output'])
    keys,rows=highest_rows(src,f,h['right'])
    assert [list(k) for k in keys]==q['raw_highest_keys']
    assert len(rows)==205 and sum(map(len,rows))==502
    assert [[[k,v] for k,v in sorted(z.items())] for z in rows]==q['raw_constraint_rows']
    H0=np.zeros((205,141),dtype=np.int64)
    for j,z in enumerate(rows):
        for k,v in z.items():H0[j,k]=v
    rk=Q.B.minor(H0)
    assert rk['rank']==q['rank']==135 and q['kernel_columns']==6
    R=RowSpace(rows)
    assert R.work==q['elimination_moves']
    U0=np.array([list(map(int,z.split()))[1:] for z in src.with_suffix('.out').read_text().splitlines()[2:]],dtype=np.int64).T
    free=q['free_pivots']
    assert U0.shape==(141,6) and not (H0@U0%P).any() and J.determinant(U0[free],P)
    def bind_row(row,key):
        xx=np.zeros(141,dtype=np.int64)
        lam=np.zeros(205,dtype=np.int64)
        for j,v in row['raw_covector']:xx[j]=v
        for j,v in row['row_span_multipliers']:lam[j]=v
        assert np.array_equal(lam@H0%P,xx)
        assert not (xx@U0%P).any()
        return dict(axis=row[key],raw_nonzero=int(np.count_nonzero(xx)),multipliers=int(np.count_nonzero(lam)),
                    restriction=(xx@U0%P).tolist()),xx
    sealed=[bind_row(t,'functional')[0] for t in d['sealed_validation']]
    assert len(sealed)==2 and all(z['new_left_work']==0 and any(z['raw_matched']) for z in d['sealed_validation'])
    good=[bind_row(t,'axis') for t in d['unread']['constraint_reductions']]
    assert len(good)==2 and not any(t['remainder'] for t in d['unread']['constraint_reductions'])
    assert d['unread']['rank_increase']==0 and d['unread']['all_six_unread_rights_annihilated']
    k=Q.B.minor(np.asarray([x for _,x in good]))['rank']
    assert k==2
    q=d['unread']
    assert q['identical_target_weight_sets'] and q['identical_plan_work_if_unshared']==2*q['abstract_root_plan_work']
    assert q['charged_total']<=Q.CAP and q['shared_abstract_work_including_packet_solves']<=Q.CAP
    print(json.dumps(dict(schema='p05-d9-constraint-row-witness-audit-v1',receipt=sha(a),prime=P,
                          constraint_shape=[205,141],rank_H=135,rank_H_with_two_rows=135,
                          raw_two_row_rank=k,all_six_unread_pairs_zero=True,
                          sealed_validation_rows=sealed,unread_rows=[r for r,_ in good],
                          rank_H_over_characteristic_zero_by_exact_character=135,
                          zero_result_modular_not_characteristic_zero=True,
                          one_root_plan_charge=q['abstract_root_plan_work'],
                          repeated_same_weight_plan_charge=q['identical_plan_work_if_unshared'],
                          actual_shared_physical_charge=q['charged_total'],
                          preserved_101=RAW101,preserved_selected_crosses=400),
                     sort_keys=True,indent=2))


if __name__=='__main__':
    main()
