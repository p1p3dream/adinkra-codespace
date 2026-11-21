#!/usr/bin/env python3
"""Replicate exact factor maps over the complete scalar radical index."""

import hashlib
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
INDEX = BASE / 'coupled_vector_320_full_scalar_band_index_v1.json'
FACTOR = BASE / 'coupled_vector_320_full_active_factor_blocks_v1.json'
EVEN = BASE / 'coupled_vector_320_full_active_even_blocks_v1.json'
ODD = BASE / 'coupled_vector_320_full_active_odd_blocks_v1.json'
OUT = BASE / 'coupled_vector_320_full_scalar_active_diagonal_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    index = json.loads(INDEX.read_text())
    assert index['passed'] and json.loads(FACTOR.read_text())['passed']
    blocks = {
        'even': {tuple(x['weight_doubled']): x for x in json.loads(EVEN.read_text())['blocks']},
        'odd': {tuple(x['weight_doubled']): x for x in json.loads(ODD.read_text())['blocks']},
    }
    source = defaultdict(list)
    target = defaultdict(list)
    for line in index['source_line_ids']:
        source[(line['radical_degree'], tuple(line['radical_weight_doubled']))].append(line)
    for line in index['target_line_ids']:
        target[(line['radical_degree'], tuple(line['radical_weight_doubled']))].append(line)
    allowed = {tuple(pair) for pair in index['allowed_band_support']['diagonal_active']}
    entries = []
    checked_pairs = 0
    source_only_lines = 0
    rank_by_degree = [0] * 17
    for (degree, weight), source_lines in sorted(source.items()):
        target_lines = target.get((degree, weight), [])
        if not target_lines:
            source_only_lines += len(source_lines)
            continue
        block = blocks['even' if degree % 2 == 0 else 'odd'][weight]
        rank_by_degree[degree] += block['exact_coefficient_rank']
        assert len(source_lines) == block['source_columns']
        assert len(target_lines) == block['target_rows']
        assert block['full_tensor_residual_nonzero_cells'] == 0
        denominator = block['coefficient_denominator']
        for row in target_lines:
            for column in source_lines:
                r = row['factor_highest_copy']
                c = column['factor_highest_copy']
                assert (row['row'], column['column']) in allowed
                real, imag = block['coefficient_numerators'][r][c]
                checked_pairs += 1
                if real or imag:
                    entries.append([row['row'], column['column'], real, imag, denominator])
    assert checked_pairs == 3248
    assert source_only_lines > 0
    assert sum(rank_by_degree) == 328
    report = {
        'schema': 'coupled-vector-320-full-scalar-active-diagonal-v1',
        'passed': True,
        'shape': [496, 393],
        'allowed_diagonal_pairs_checked': checked_pairs,
        'nonzero_rational_gaussian_entries': len(entries),
        'source_lines_with_no_equal_weight_target': source_only_lines,
        'diagonal_active_rank_by_radical_degree': rank_by_degree,
        'diagonal_active_total_rank': sum(rank_by_degree),
        'diagonal_active_nullity': 393 - sum(rank_by_degree),
        'diagonal_active_cokernel_dimension': 496 - sum(rank_by_degree),
        'entries': entries,
        'coefficient_rule': 'The scalar line is the coevaluation of a factor highest copy with the unique radical irrep dual. The active derivative acts only on the factor and preserves radical degree, so its scalar-line matrix is the same exact highest-factor matrix under the common radical coevaluation normalization.',
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (INDEX, FACTOR, EVEN, ODD, Path(__file__))},
        'boundary': 'Complete active diagonal of the scalar operator in the abstract coevaluation basis, not yet the regular integral lattice basis. Radical wedge and first-s contraction bands, normalized Fhat row, odd16 block and DVR valuations remain open.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'shape': [496, 393], 'allowed': checked_pairs,
                      'nonzero': len(entries),
                      'source_only': source_only_lines}))


if __name__ == '__main__':
    main()
