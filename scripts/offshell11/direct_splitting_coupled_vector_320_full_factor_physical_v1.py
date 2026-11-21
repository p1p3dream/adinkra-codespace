#!/usr/bin/env python3
"""Join every factor-highest basis to the certified physical frames."""

import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_even_factor_degree4_physical_v1 as even
import direct_splitting_coupled_vector_320_odd_factor_degree5_new_physical_v1 as odd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FULL = BASE / 'coupled_vector_320_full_factor_highest_v1.json'
AUDIT = BASE / 'coupled_vector_320_full_factor_highest_audit_v1.json'
EVEN_ADAPTER = BASE / 'coupled_vector_320_full_even_factor_highest_adapter_v1.json'
ODD_ADAPTER = BASE / 'coupled_vector_320_full_odd_factor_highest_adapter_v1.json'
EVEN_PHYSICAL = BASE / 'coupled_vector_320_full_even_factor_physical_v1.json'
ODD_PHYSICAL = BASE / 'coupled_vector_320_full_odd_factor_physical_v1.json'
OUT = BASE / 'coupled_vector_320_full_factor_physical_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def blocks(full, name):
    return [value for _, value in sorted(full['factors'][name].items(),
                                         key=lambda item: tuple(int(x) for x in item[0].split(',')))]


def write_adapter(path, full, source_name, target_name):
    data = {
        'schema': 'coupled-vector-320-full-factor-highest-adapter-v1',
        'passed': True,
        'source': blocks(full, source_name),
        'target': blocks(full, target_name),
        'source_factor_name': source_name,
        'target_factor_name': target_name,
        'full_factor_highest_sha256': sha(FULL),
        'boundary': 'Exact transport of complete abstract factor bases to an existing physical-frame converter.'
    }
    serialized = json.dumps(data, indent=2, sort_keys=True) + '\n'
    if path.exists():
        assert path.read_text() == serialized
    else:
        path.write_text(serialized)


def run_converter(module, adapter, output):
    module.HIGHEST = adapter
    module.OUT = output
    if output.exists():
        receipt = json.loads(output.read_text())
        assert receipt['passed'] and receipt['input_sha256'][str(adapter.relative_to(ROOT))] == sha(adapter)
    else:
        module.main()
    return json.loads(output.read_text())


def main():
    full = json.loads(FULL.read_text())
    audit = json.loads(AUDIT.read_text())
    assert full['passed'] and audit['passed']
    write_adapter(EVEN_ADAPTER, full, 'source_external_physical_even',
                  'target_external_physical_odd')
    write_adapter(ODD_ADAPTER, full, 'source_external_physical_odd',
                  'target_external_physical_even')
    even_receipt = run_converter(even, EVEN_ADAPTER, EVEN_PHYSICAL)
    odd_receipt = run_converter(odd, ODD_ADAPTER, ODD_PHYSICAL)
    counts = {
        'source_even_blocks': len(even_receipt['source']),
        'source_odd_blocks': len(odd_receipt['source']),
        'target_even_blocks': len(odd_receipt['target']),
        'target_odd_blocks': len(even_receipt['target']),
    }
    assert counts == {'source_even_blocks': 18, 'source_odd_blocks': 9,
                      'target_even_blocks': 9, 'target_odd_blocks': 16}
    assert all(len(block['lines']) == full['factors'][name][
               ','.join(map(str, block['weight_doubled']))]['highest_lines']
               for receipt, side, name in (
                   (even_receipt, 'source', 'source_external_physical_even'),
                   (even_receipt, 'target', 'target_external_physical_odd'),
                   (odd_receipt, 'source', 'source_external_physical_odd'),
                   (odd_receipt, 'target', 'target_external_physical_even'))
               for block in receipt[side])
    report = {
        'schema': 'coupled-vector-320-full-factor-physical-v1',
        'passed': True,
        'factor_blocks': counts,
        'physical128_reconstruction_checks': (
            even_receipt['physical128_reconstruction_checks'] +
            odd_receipt['source_physical128_reconstruction_and_trace_checks']),
        'physical_gamma_trace_checks': (
            even_receipt['physical_gamma_trace_checks'] +
            odd_receipt['target_dual_gamma_trace_checks']),
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (FULL, AUDIT, EVEN_ADAPTER, ODD_ADAPTER,
                          EVEN_PHYSICAL, ODD_PHYSICAL,
                          Path(even.__file__), Path(odd.__file__),
                          Path(__file__))},
        'boundary': 'Complete physical-frame factor-highest bases. Radical invariant pairings, 393/496 scalar basis vectors, complete integral DVR operator and physical readout remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'counts': counts}), flush=True)


if __name__ == '__main__':
    main()
