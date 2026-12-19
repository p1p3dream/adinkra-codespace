#!/usr/bin/env python3
"""Bind the exact 18-line first-lift scalar obstruction evidence."""

from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(name):
    path = BASE / name
    value = json.loads(path.read_text())
    assert value['passed'], name
    return path, value


def main():
    names = [
        'theta12_prior428_selected_kernel_completeness_v1.json',
        'theta12_prior428_selected_kernel_completeness_independent_v1.json',
        'theta12_j6_j8_whole38_exact_selected_kernel_v1.json',
        'theta12_six_missing159_abi_binding_v2.json',
        'theta12_six_missing159_abi_binder_independent_v1.json',
        'theta12_all18_complete_source_response_v1.json',
        'theta12_all18_new_k7_84n_allrows_adjoint_audit_v1.json',
        'theta12_all18_free34_k7_84n_forward_canary_v1.json',
        'theta12_all18_free35_k7_84n_forward_canary_v1.json',
        'theta12_all18_free36_k7_84n_forward_canary_v1.json',
        'theta12_all18_scalar_dual_rowspace_v1.json',
        'theta12_all18_relaxed_exact_quotient_v1.json',
        'theta12_all18_relaxed_exact_independent_v1.json',
        'theta12_six_full_relaxed_exact_quotient_v1.json',
    ]
    entries = {name: read(name) for name in names}
    prior = entries[names[0]][1]
    selected = entries[names[2]][1]
    abi = entries[names[3]][1]
    source = entries[names[5]][1]
    allrows = entries[names[6]][1]
    scalar = entries[names[10]][1]
    quotient = entries[names[11]][1]
    assert prior['nuisance']['rank'] == 174
    assert prior['joined']['rank'] == 194
    assert prior['complete_projected_source_kernel_dimension'] == 18
    assert selected['free_source_labels'] == source['source_labels']
    assert abi['columns'] == 159 and abi['middle_exact_coefficient_checks'] == 71684
    assert allrows['exact_real_imag_checks'] == 1068
    assert quotient['correction_columns'] == 513
    assert quotient['exact_correction_rank'] == 420
    assert quotient['source_quotient_rank'] == 4
    assert quotient['source_quotient_kernel_dimension'] == 14
    assert scalar['scalar_row_identity_checks'] == 72
    assert scalar['lower_correction_max_radical_degree'] == 4
    assert scalar['target_min_radical_degree'] == 6
    assert quotient['kernel_scalar_zero_checks'] == 56
    for label in (34, 35, 36):
        canary = entries[f'theta12_all18_free{label}_k7_84n_forward_canary_v1.json'][1]
        assert canary['free_source_label'] == label and canary['action_hits'] > 0
        assert canary['one_record_doubling_mutation']['doubling_delta'] != [[0, 1], [0, 1]]
    receipt = {
        'schema': 'strict330-theta10-all18-selected-first-lift-evidence-binder-v1',
        'passed': True,
        'complete_prior_selected_source_projection_dimension': 18,
        'complete_prior_selected_target_real_rows': 428,
        'complete_relaxed_correction_columns': 513,
        'relaxed_target_real_rows': 1172,
        'exact_correction_rank': 420,
        'exact_source_quotient_rank': 4,
        'exact_source_quotient_kernel_dimension': 14,
        'j7_j8_scalar_rows_in_obstruction_rowspace': True,
        'source_specific_lower_correction_max_radical_degree': 4,
        'new_source_original_forward_labels': [34, 35, 36],
        'combined_independent_source_review_pending': True,
        'scope': 'Immutable evidence binder: the 18 source projections are complete for the earlier selected428-row necessary gate, and on those 18 source lines the complete513-column relaxed selected1172-row first-lift quotient has rank4 with all four L330 j7/j8 scalar coordinate rows in its obstruction rowspace. This does not prove the earlier selected rows are a sufficient lift test, an intrinsic Fhat head, a physical quotient, or an off-shell result. Separate combined independent review of the new source ABI is pending.',
        'bindings': {str(path.relative_to(ROOT)): digest(path)
                     for path, value in entries.values()} |
                    {str(Path(__file__).relative_to(ROOT)): digest(Path(__file__))},
    }
    output = BASE / 'theta12_all18_selected_first_lift_binder_v1.json'
    assert not output.exists()
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(output.relative_to(ROOT), digest(output))


if __name__ == '__main__':
    main()
