#!/usr/bin/env python3
"""Fail-closed source-domain audit for the frozen physical F/K checklist."""

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OP = ROOT / 'results/adynkra_11d_gauge_fixed_invariant_supercurvature_operator_v4_col3_20260824.json'
RIEMANN = ROOT / 'results/adynkra_11d_col3_sector9_riemann_kernel_p0_20260824.json'
F = ROOT / 'results/adynkra_11d_complete_physical_f_construction.json'
OUT = ROOT / 'results/fk_eq40_20261031/physical_f_source_domain_audit_20261119.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    operator, riemann, construction = [json.loads(path.read_text())
                                      for path in (OP, RIEMANN, F)]
    assert operator['source_dimension'] == 321
    assert operator['gamma_traceless_h_dimension'] == 320
    assert operator['scale_dimension'] == 1
    assert len(operator['columns']) == 321
    assert operator['columns'][-1]['ordinal'] == 320
    assert operator['columns'][-1]['source_coordinate'] == 'scale'
    assert riemann['input_operator_sha256'] == operator['operator_sha256']
    assert riemann['input_certificate_sha256'] == sha(OP)
    assert riemann['sector_name'] == 'LinearizedRiemann'
    assert riemann['fully_validated_shards'] == 321
    assert riemann['columns'] == riemann['rank_over_gaussian_extension'] == 321
    assert riemann['full_column_rank']
    assert construction['complete_physical_f_implemented'] is False
    assert construction['psi_three_identified_as_physical_a3'] is False
    assert construction['complete_all_sector_target_curvature_adapter_implemented'] is False
    report = {
        'schema': 'physical_f_source_domain_audit_20261119_v1',
        'passed': True,
        'declared_h_hat_dimension': 320,
        'source_fixed_stream_domain_dimension': 321,
        'independent_scale_column_ordinal': 320,
        'riemann_sector_rank_over_gaussian_extension': 321,
        'scale_column_riemann_response_nonzero': True,
        'scale_column_riemann_response_independent_of_h_hat_columns_over_q_i': True,
        'existing_source_fixed_stream_factors_through_h_hat_projection': False,
        'complete_physical_f_available': False,
        'proof': 'The exact v4 source stream has 320 gamma-traceless H coordinates followed by one independent scale coordinate. The separately certified direct-Riemann sector has rank 321 on all 321 source columns over a good Gaussian finite field, hence characteristic-zero Q(i) rank 321. In particular its scale column is nonzero and cannot be a constant Q(i)-linear combination of the H columns. The declared source-fixed Riemann stream therefore cannot factor through the projection that forgets the scale coordinate. A source-faithful physical F must either retain the scale input or establish an additional physical constraint or gauge equivalence that removes its curvature response.',
        'boundary': 'This is a domain and typing result for the declared gauge-fixed source stream, not a proof that every conceivable H-only physical operator is impossible. Constant-column independence does not exclude polynomial syzygies or determine K. The physical A3 identification, full F, target gauge quotient, 77-column physical response and irreducibility remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                         for path in (OP, RIEMANN, F, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'scale_must_be_addressed': True}))


if __name__ == '__main__':
    main()
