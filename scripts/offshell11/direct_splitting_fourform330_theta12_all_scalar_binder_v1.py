#!/usr/bin/env python3
"""Bind exact per-grade scalar exclusions into one scoped parent theorem."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_all_scalar_strict_parent_binder_v1.json'
CHAR=BASE/'theta12_theta10_scalar_all_grade_character_v1.json'
SPECS={
    1:('theta12_whole_low_gate_exact_v1.json','theta12_whole_low_gate_independent_v1.json',
       'all_457_columns_exact_residual_zero','all_457_scalar_row_identity_residuals_zero'),
    2:('theta12_j2_first_lift_j4_exact_v1.json','theta12_j2_first_lift_j4_independent_v1.json',
       'all_823_columns_exact_residual_zero','all_823_sectorwise_scalar_identity_residuals_zero'),
    3:('theta12_j3_full_first_lift_j5_exact_v1.json','theta12_j3_full_first_lift_j5_independent_v1.json',
       'both_identities_all_1282_columns_exact_zero','all_columns_exact_equal'),
    4:('theta12_j4_j6_16_full_prefix_exact_v1.json','theta12_j4_j6_16_full_prefix_independent_v1.json',
       'both_identities_all_1746_columns_exact_zero','all_columns_exact_equal'),
    5:('theta12_j5_j7_16_full_prefix_exact_v1.json','theta12_j5_j7_16_full_prefix_independent_v1.json',
       'all_five_identities_all_2133_columns_exact_zero','all_columns_exact_equal'),
    6:('theta12_j6_on_j7_gate_exact_v1.json','theta12_j6_on_j7_gate_independent_v1.json',
       'both_identities_all_2133_columns_exact_zero','all_columns_exact_equal'),
    7:('theta12_j7_j8_exact_v1.json','theta12_j7_j8_independent_v1.json',
       'both_identities_all_2394_columns_exact_zero','all_columns_exact_equal'),
    8:('theta12_j8_second_j6_full_exact_compact_v1.json','theta12_j8_second_j6_full_independent_v1.json',
       'identity_all_2928_columns_exact_zero','all_columns_exact_equal'),
    9:('theta12_j9_j10_exact_v1.json','theta12_j9_j10_independent_v1.json',
       'identity_all_2610_columns_exact_zero','all_columns_exact_equal'),
}


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    character=json.loads(CHAR.read_text());assert character['passed']
    counts=character['scalar_multiplicity_by_radical_grade']
    assert counts==[0,1,1,2,2,5,2,2,1,1,0]
    assert character['total_scalar_multiplicity']==17
    grades=[];bindings={str(CHAR.relative_to(ROOT)):sha(CHAR)}
    for grade,(exact_name,replay_name,exact_flag,replay_flag) in SPECS.items():
        exact_path=BASE/exact_name;replay_path=BASE/replay_name
        exact=json.loads(exact_path.read_text());replay=json.loads(replay_path.read_text())
        assert exact['passed'] and replay['passed']
        assert exact[exact_flag] is True and replay[replay_flag] is True
        if grade in (3,4,6,7):
            assert len(exact['two_scalar_row_identities'])==2
        if grade==5:assert len(exact['five_scalar_row_identities'])==5
        if grade==8:
            assert exact['scalar_row_identity']['support']==1359
            assert replay['columns_replayed']==2928
        grades.append({'radical_grade':grade,'scalar_copies':counts[grade],
                       'first_excluded_momentum_order':2 if grade==8 else 1,
                       'exact_receipt':str(exact_path.relative_to(ROOT)),
                       'independent_receipt':str(replay_path.relative_to(ROOT))})
        for path in (exact_path,replay_path):bindings[str(path.relative_to(ROOT))]=sha(path)
    assert sum(x['scalar_copies'] for x in grades)==17
    bindings[str(Path(__file__).relative_to(ROOT))]=sha(Path(__file__))
    report={'schema':'direct-splitting-fourform330-theta12-all-scalar-strict-parent-binder-v1',
            'passed':True,'target_theta_degree':10,
            'scalar_multiplicity_by_radical_grade':counts,
            'all_17_scalar_copies_excluded':True,
            'grades':grades,'bindings':bindings,
            'boundary':'Only regular theta12-leading strict fourform330 P320 D constructions at fixed nonzero null momentum. The binder joins scoped exact certificates; it does not prove unrestricted irreducibility, changed-parent nonexistence, or off-shell closure.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'grades':len(grades),'scalar_copies':17}))


if __name__=='__main__':main()
