#!/usr/bin/env python3
"""Recompute packet-local deterministic receipts without overwriting them."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / 'scripts/offshell11'
WORK = ROOT / 'docs/11d-offshell-work'
CHECKS = [
    ('verify_component_samples.py', 'P00/component-samples-v4.json'),
    ('verify_source_bf_metric_fb.py', 'P00/source-bf-metric-fb-v1.json'),
    ('verify_source_threeform_fb.py', 'P00/source-threeform-fb-v1.json'),
    ('verify_part2_conventions.py', 'P00/part2-conventions-v1.json'),
    ('certify_signature_volume.py', 'P00/signature-volume-v1.json'),
    ('verify_source_scalar_adapter.py', 'P00/source-scalar-adapter-v2.json'),
    ('verify_source_metric_hessian.py', 'P00/source-metric-hessian-v1.json'),
    ('verify_source_form_hessian.py', 'P00/source-form-hessian-v1.json'),
    ('verify_source_gravitino_kinetic.py', 'P00/source-gravitino-kinetic-v1.json'),
    ('verify_source_fermion_antifield.py', 'P00/source-fermion-antifield-v1.json'),
    ('estimate_sparse_closure_products.py', 'P00/sparse-closure-product-census-v1.json'),
    ('verify_bf_import_fixture.py', 'P01/bf-alpha0-metric-validation.json'),
    ('verify_fb_import_fixture.py', 'P01/fb-p0-alpha0-metric-div6-validation.json'),
    ('certify_generic_gauge_rank.py', 'P03/generic-gauge-rank.json'),
    ('certify_clifford_size.py', 'P03/clifford-size-controls.json'),
]
V2_EXTRA = [('certify_translation_bilinear.py', 'P03/translation-bilinear-rank.json')]
V3_EXTRA = [
    ('verify_producer_elf_abi.py', 'P00/producer-elf-abi-v1.json'),
    ('verify_producer_stats_layout.py', 'P00/producer-stats-layout-v1.json'),
]
V4_EXTRA = [('verify_threeform_import_fixtures.py', 'P01/threeform-import-validation.json')]
V5_EXTRA = [('verify_metric_composition_fixture.py', 'P01/metric-composition-validation.json')]
V6_EXTRA = [('verify_minimal_closure_witnesses.py', 'P00/minimal-closure-witnesses-v1.json')]
V7_EXTRA = [('verify_product_mutation_witness.py', 'P00/product-mutation-witness-v1.json')]
V8_EXTRA = [('estimate_first_slice_sparse_work.py', 'P00/first-slice-sparse-work-v1.json')]
V9_EXTRA = [('certify_first_slice_support.py', 'P00/first-slice-support-v1.json')]
V10_EXTRA = [('verify_formal_free_action_pullback.py', 'P00/formal-free-action-pullback-v1.json')]
V11_EXTRA = [('verify_producer_elf_sections.py', 'P00/producer-elf-sections-v1.json')]
V12_EXTRA = [('verify_source_majorana_row.py', 'P00/source-majorana-row-v1.json')]
V13_EXTRA = [('verify_fourier_sign_branches.py', 'P00/fourier-sign-branches-v1.json')]
V14_EXTRA = [('verify_clifford_phase_branches.py', 'P00/clifford-phase-branches-v1.json')]
V15_EXTRA = [('certify_even_spinor_span.py', 'P00/even-spinor-span-v1.json')]
V16_EXTRA = [('check_grassmann_reality_parity.py', 'P00/grassmann-reality-parity-v1.json')]
V17_EXTRA = [('check_real_structure_transport.py', 'P00/real-structure-transport-v1.json')]
V18_EXTRA = [
    ('check_grassmann_reality_parity_v2.py', 'P00/grassmann-reality-parity-v2.json'),
    ('check_real_structure_transport_v2.py', 'P00/real-structure-transport-v2.json'),
]
V19_EXTRA = [('check_interacting_action_star_parity.py', 'P00/interacting-action-star-parity-v1.json')]
V20_EXTRA = [('verify_formal_free_action_pullback_v2.py', 'P00/formal-free-action-pullback-v2.json')]


def main():
    if sys.argv[1:] not in ([], ['--v1'], ['--v2'], ['--v3'], ['--v4'], ['--v5'], ['--v6'], ['--v7'], ['--v8'], ['--v9'], ['--v10'], ['--v11'], ['--v12'], ['--v13'], ['--v14'], ['--v15'], ['--v16'], ['--v17'], ['--v18'], ['--v19']):
        raise SystemExit('usage: verify_receipt_sweep.py [--v1|--v2|--v3|--v4|--v5|--v6|--v7|--v8|--v9|--v10|--v11|--v12|--v13|--v14|--v15|--v16|--v17|--v18|--v19]')
    version = int(sys.argv[1][3:]) if len(sys.argv) == 2 else 20
    results = []
    selected = (CHECKS + (V2_EXTRA if version >= 2 else [])
                + (V3_EXTRA if version >= 3 else []) + (V4_EXTRA if version >= 4 else [])
                + (V5_EXTRA if version >= 5 else []) + (V6_EXTRA if version >= 6 else [])
                + (V7_EXTRA if version >= 7 else []) + (V8_EXTRA if version >= 8 else [])
                + (V9_EXTRA if version >= 9 else []) + (V10_EXTRA if 10 <= version <= 19 else [])
                + (V11_EXTRA if version >= 11 else []) + (V12_EXTRA if version >= 12 else [])
                + (V13_EXTRA if version >= 13 else []) + (V14_EXTRA if version >= 14 else [])
                + (V15_EXTRA if version >= 15 else [])
                + (V16_EXTRA if 16 <= version <= 17 else [])
                + (V17_EXTRA if version == 17 else [])
                + (V18_EXTRA if version >= 18 else []) + (V19_EXTRA if version >= 19 else [])
                + (V20_EXTRA if version >= 20 else []))
    for script, receipt in selected:
        expected = (WORK / receipt).read_bytes()
        completed = subprocess.run([sys.executable, str(SCRIPT / script)], cwd=ROOT,
                                   check=True, capture_output=True, timeout=90)
        if completed.stdout != expected:
            raise ValueError(f'deterministic receipt mismatch: {script} -> {receipt}')
        results.append({'script': script, 'receipt': receipt,
                        'receipt_sha256': hashlib.sha256(expected).hexdigest()})
    print(json.dumps({'schema': f'offshell11-receipt-sweep-v{version}',
                      'checks': len(results), 'all_byte_identical': True,
                      'scope': 'deterministic local receipt recheck, not independent closure or packet acceptance',
                      'receipts': results}, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
