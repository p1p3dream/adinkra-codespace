#!/usr/bin/env python3
"""Bind the independent j2 first-lift scalar obstruction controls."""
import hashlib
import json
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/direct_splitting_fourform330_d1_20261031'
OUT=BASE/'theta12_j2_first_lift_consolidation_v1.json'


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    names=('theta12_scalar_target_theta10_j2_basis_v1.json',
           'theta12_j2_first_lift_j4_mod_v1.json',
           'theta12_j2_first_lift_j4_exact_v1.json',
           'theta12_j2_first_lift_j4_independent_v1.json',
           'theta12_k5_compact_j4_mod_parity_v1.json',
           'theta12_j2_scalar_forward_k2_84p_copy0_v1.json',
           'theta12_j2_scalar_forward_k3_126_copy0_v1.json',
           'theta12_j2_scalar_forward_k4_84n_copy0_v1.json',
           'theta12_momentum_forward_k4_36_j4_16_copy0_v1.json',
           'theta14_correction_forward_k5_36_j4_16_copy0_v1.json')
    paths=[BASE/name for name in names]
    data=[json.loads(path.read_text()) for path in paths]
    assert all(x['passed'] for x in data)
    target,mod,exact,independent,parity,*canaries=data
    assert target['invariant_dimension']==1 and target['coordinate_value']==[2,0]
    assert all(x['joint_rank']==x['j2_scalar_augmented_rank']==659
               for x in mod['two_prime_results'])
    assert exact['identity_support']==196 and exact['all_823_columns_exact_residual_zero']
    assert independent['source_columns_checked']==432
    assert independent['correction_columns_checked']==391
    assert parity['two_prime_entrywise_parity']
    assert all(x.get('adjoint_equal',x.get('all_projected_coordinates_equal',False))
               for x in canaries)
    report={'schema':'direct-splitting-fourform330-theta12-j2-first-lift-consolidation-v1',
            'passed':True,'scalar_grade':2,'source_columns':432,
            'correction_columns':391,'scalar_row_identity_terms':196,
            'independent_all_823_column_replay':True,
            'two_prime_k5_symbol_entrywise_parity':True,
            'direct_original_forward_canaries':len(canaries),
            'bindings':{str(path.relative_to(ROOT)):sha(path) for path in paths},
            'boundary':'The j2 scalar head is zero for any regular theta12 first lift in the strict fourform330 projected P320 D parent at fixed null momentum. Other theta12 scalar grades, changed parents, intrinsic Fhat, physical quotient and off-shell closure remain open.'}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'receipt':str(OUT.relative_to(ROOT)),'sha256':sha(OUT),
                      'identity_terms':196,'canaries':len(canaries)}))


if __name__=='__main__':main()
