#!/usr/bin/env python3
"""All diagonal FK active-factor blocks in the complete scalar inventory."""

import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_fk_degree4_factor_block_v1 as even_map
import direct_splitting_coupled_vector_320_fk_degree3_factor_block_v1 as odd_map

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
EVEN_PHYSICAL = BASE / 'coupled_vector_320_full_even_factor_physical_v1.json'
ODD_PHYSICAL = BASE / 'coupled_vector_320_full_odd_factor_physical_v1.json'
PHYSICAL_AUDIT = BASE / 'coupled_vector_320_full_factor_physical_audit_v1.json'
EVEN_ADAPTER = BASE / 'coupled_vector_320_full_active_even_adapter_v1.json'
ODD_ADAPTER = BASE / 'coupled_vector_320_full_active_odd_adapter_v1.json'
EVEN_BLOCKS = BASE / 'coupled_vector_320_full_active_even_blocks_v1.json'
ODD_BLOCKS = BASE / 'coupled_vector_320_full_active_odd_blocks_v1.json'
OUT = BASE / 'coupled_vector_320_full_active_factor_blocks_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_adapter(source, output):
    data = json.loads(source.read_text())
    assert data['passed']
    source_by = {tuple(block['weight_doubled']): block for block in data['source']}
    target_by = {tuple(block['weight_doubled']): block for block in data['target']}
    common = sorted(set(source_by) & set(target_by))
    adapter = {
        'schema': 'coupled-vector-320-full-active-factor-adapter-v1',
        'passed': True,
        'source': [source_by[weight] for weight in common],
        'target': [target_by[weight] for weight in common],
        'source_only_weights': [list(weight) for weight in sorted(set(source_by) - set(target_by))],
        'target_only_weights': [list(weight) for weight in sorted(set(target_by) - set(source_by))],
        'physical_receipt_sha256': sha(source),
        'boundary': 'Only equal-weight factor pairs can have a Spin9-equivariant active derivative.'
    }
    serialized = json.dumps(adapter, indent=2, sort_keys=True) + '\n'
    if output.exists():
        assert output.read_text() == serialized
    else:
        output.write_text(serialized)
    return common, adapter


def run_converter(module, adapter, output):
    module.PHYSICAL = adapter
    module.OUT = output
    if output.exists():
        report = json.loads(output.read_text())
        assert report['passed'] and report['input_sha256'][str(adapter.relative_to(ROOT))] == sha(adapter)
    else:
        module.main()
        report = json.loads(output.read_text())
    return report


def main():
    assert json.loads(PHYSICAL_AUDIT.read_text())['passed']
    even_weights, even_adapter = write_adapter(EVEN_PHYSICAL, EVEN_ADAPTER)
    odd_weights, odd_adapter = write_adapter(ODD_PHYSICAL, ODD_ADAPTER)
    assert len(even_weights) == 16 and len(odd_weights) == 8
    assert even_adapter['source_only_weights'] == [[4, 4, 4, 0], [4, 4, 4, 2]]
    assert odd_adapter['source_only_weights'] == [[5, 3, 3, 3]]
    assert odd_adapter['target_only_weights'] == [[7, 1, 1, 1]]
    even = run_converter(even_map, EVEN_ADAPTER, EVEN_BLOCKS)
    odd = run_converter(odd_map, ODD_ADAPTER, ODD_BLOCKS)
    assert len(even['blocks']) == 16 and len(odd['blocks']) == 8
    assert all(block['full_tensor_residual_nonzero_cells'] == 0
               for block in even['blocks'] + odd['blocks'])
    report = {
        'schema': 'coupled-vector-320-full-active-factor-blocks-v1',
        'passed': True,
        'equal_weight_even_blocks': len(even['blocks']),
        'equal_weight_odd_blocks': len(odd['blocks']),
        'source_only_zero_by_equivariance': 3,
        'target_only_irreps': odd_adapter['target_only_weights'],
        'all_full_tensor_inclusion_residuals_zero': True,
        'rank_by_parity_and_weight': {
            'even': [[*block['weight_doubled'], block['exact_coefficient_rank'],
                      block['source_columns'], block['target_rows']]
                     for block in even['blocks']],
            'odd': [[*block['weight_doubled'], block['exact_coefficient_rank'],
                     block['source_columns'], block['target_rows']]
                    for block in odd['blocks']],
        },
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (EVEN_PHYSICAL, ODD_PHYSICAL, PHYSICAL_AUDIT,
                          EVEN_ADAPTER, ODD_ADAPTER, EVEN_BLOCKS, ODD_BLOCKS,
                          Path(even_map.__file__), Path(odd_map.__file__),
                          Path(__file__))},
        'boundary': 'Complete diagonal active-factor maps only. Radical wedge and s-linear contraction off-diagonal scalar maps, integral pairing normalization, Fhat readout, and odd16 block remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'blocks': [len(even['blocks']), len(odd['blocks'])]}))


if __name__ == '__main__':
    main()
