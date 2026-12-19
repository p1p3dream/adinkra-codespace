#!/usr/bin/env python3
"""Exact Spin9 Hodge duality and PBW band relation on radical exterior 16."""

import hashlib
import json
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import p06_grade24_h3_type768_highest_gate as spinor

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'coupled_vector_320_radical_hodge_band_duality_v1.json'
FULL = (1 << 16) - 1


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    assert all(phase[a] == phase[15 - a] for a in range(16))
    metric = np.zeros((16, 16), dtype=np.int64)
    for a in range(16):
        metric[a, 15 - a] = phase[a]
    assert np.array_equal(metric, metric.T)
    assert np.array_equal(metric @ metric, np.eye(16, dtype=np.int64))
    root_checks = []
    for root in range(4):
        generator = np.zeros((16, 16), dtype=np.int64)
        for a in range(16):
            nxt = lower.spinor_lower(a, root)
            if nxt is not None:
                generator[nxt, a] = 1
        residual = generator.T @ metric + metric @ generator
        assert not np.any(residual) and np.trace(generator) == 0
        root_checks.append({'root': root,
                            'metric_residual_nonzero_cells': 0,
                            'generator_trace': 0,
                            'generator_nonzero_cells': int(np.count_nonzero(generator))})

    reverse = [0] * (FULL + 1)
    hsign = [0] * (FULL + 1)
    hsign[0] = 1
    for mask in range(1, FULL + 1):
        bit = mask & -mask
        a = bit.bit_length() - 1
        previous = mask ^ bit
        reverse[mask] = reverse[previous] | (1 << (15 - a))
        hsign[mask] = hsign[previous] * ((-1) ** (15 - a)) * phase[a]
    image = [FULL ^ reverse[mask] for mask in range(FULL + 1)]
    for mask in range(FULL + 1):
        assert image[image[mask]] == mask
        assert hsign[mask] * hsign[image[mask]] == (-1) ** mask.bit_count()

    wedge_checks = contraction_checks = 0
    for beta in range(16):
        a = 15 - beta
        for mask in range(FULL + 1):
            k = mask.bit_count()
            if not (mask & (1 << a)):
                new_mask = mask | (1 << a)
                left = (-1) ** (mask & ((1 << a) - 1)).bit_count()
                left *= hsign[new_mask]
                right_mask = image[mask]
                assert right_mask & (1 << beta)
                right = (-1) ** k * phase[a] * hsign[mask]
                right *= (-1) ** (right_mask & ((1 << beta) - 1)).bit_count()
                assert image[new_mask] == (right_mask ^ (1 << beta))
                assert left == right
                wedge_checks += 1
            if mask & (1 << beta):
                new_mask = mask ^ (1 << beta)
                left = (-1) ** (mask & ((1 << beta) - 1)).bit_count()
                left *= hsign[new_mask]
                right_mask = image[mask]
                assert not (right_mask & (1 << a))
                right = (-1) ** (k - 1) * phase[beta] * hsign[mask]
                right *= (-1) ** (right_mask & ((1 << a) - 1)).bit_count()
                assert image[new_mask] == (right_mask | (1 << a))
                assert left == right
                contraction_checks += 1
    assert wedge_checks == contraction_checks == 16 * (1 << 15)

    highest_checks = []
    radical_paths = [BASE / f'coupled_vector_320_radical_highest_k{k}_v1.json'
                     for k in range(17)]
    data = [json.loads(path.read_text())['irreps'] for path in radical_paths]
    for k in range(17):
        assert len(data[k]) == len(data[16 - k])
        for source, target in zip(data[k], data[16 - k]):
            assert source['highest_weight'] == target['highest_weight']
            transformed = {}
            for indices, value in source['basis_support']:
                mask = sum(1 << a for a in indices)
                transformed[image[mask]] = transformed.get(image[mask], 0) + (
                    hsign[mask] * value)
            expected = {sum(1 << a for a in indices): value
                        for indices, value in target['basis_support']}
            assert set(transformed) == set(expected)
            ratios = {transformed[mask] // value
                      for mask, value in expected.items()
                      if transformed[mask] % value == 0}
            assert len(ratios) == 1
            ratio = next(iter(ratios))
            assert ratio in (-1, 1)
            assert all(transformed[mask] == ratio * value
                       for mask, value in expected.items())
            highest_checks.append({'source_degree': k,
                                   'target_degree': 16 - k,
                                   'weight_doubled': source['highest_weight'],
                                   'highest_line_sign': ratio,
                                   'highest_support': len(expected)})
    report = {
        'schema': 'coupled-vector-320-radical-hodge-band-duality-v1',
        'passed': True,
        'spinor_metric_root_checks': root_checks,
        'hodge_square_states_checked': FULL + 1,
        'wedge_intertwining_cells_checked': wedge_checks,
        'contraction_intertwining_cells_checked': contraction_checks,
        'highest_line_checks': highest_checks,
        'highest_irrep_lines_checked': len(highest_checks),
        'hodge_rule': 'H(e_I)=(-1)^sum(15-i for i in I) prod(phase[i] for i in I) e_{[16] minus (15-I)}',
        'band_rules': [
            'H_{k+1} wedge_{15-beta}=(-1)^k phase[beta] contraction_beta H_k',
            'H_{k-1} contraction_beta=(-1)^(k-1) phase[beta] wedge_{15-beta} H_k'],
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (*radical_paths, Path(lower.__file__),
                          Path(spinor.__file__), Path(__file__))},
        'boundary': 'Exact radical exterior Hodge duality and PBW wedge/contraction identities. It permits upper-degree band transport after compatible scalar and physical frame normalizations are checked; it is not itself the full coupled operator or a physical-head result.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'highest_lines': len(highest_checks),
                      'wedge_cells': wedge_checks,
                      'contraction_cells': contraction_checks}))


if __name__ == '__main__':
    main()
