#!/usr/bin/env python3
"""Certify factor-swap transport for theta8 radical grades six and seven."""

import glob
import hashlib
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_lowering as lower

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'coupled_vector_320_transverse_theta8_highgrade_transport_swap_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def swap(source):
    return {(active, radical): value for (radical, active), value in source.items()}


def lower_commutes_on_seed(seed):
    source = {(tuple(r), tuple(a)): Fraction(z) for r, a, z in seed}
    for root in range(4):
        assert swap(lower.source_lower(source, root)) == lower.source_lower(swap(source), root)
    return 4


def main():
    assert not OUT.exists()
    bindings = {str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
                str(Path(lower.__file__).relative_to(ROOT)): sha(Path(lower.__file__))}
    families = []
    checked = 0
    for low, high in ((1, 7), (2, 6)):
        for label in ('36', '84', '126'):
            low_highest = (BASE / f'coupled_third_old_theta8_highest_k1_{label}_v1.json'
                           if low == 1 else
                           BASE / f'theta8_highest_k2_{label}.json')
            high_highest = (BASE / f'coupled_transverse_theta8_highest_k7_{label}_v1.json'
                            if high == 7 else
                            BASE / f'theta8_highest_k6_{label}.json')
            source = json.loads(low_highest.read_text())
            target = json.loads(high_highest.read_text())
            assert source['passed'] and target['passed']
            seeds = source['basis']
            assert target['basis'] == [[[a, r, z] for r, a, z in seed]
                                       for seed in seeds]
            checked += sum(lower_commutes_on_seed(seed) for seed in seeds)
            if low == 1:
                receipts = [BASE / f'coupled_third_old_theta8_transport_k1_{label}_v1.json']
            else:
                receipts = [Path(x) for x in sorted(glob.glob(
                    str(BASE / f'theta8_transport_k2_{label}_*.json')))]
                if label == '126':
                    receipts = [x for x in receipts if '_0_2.' not in x.name]
            covered = []
            inputs = []
            for path in receipts:
                data = json.loads(path.read_text())
                assert data['passed'] and not data.get('skipped_by_structural_support')
                payload = ROOT / data['payload']
                assert sha(payload) == data['payload_sha256']
                covered.extend(data['copies'])
                inputs.append({'receipt': str(path.relative_to(ROOT)),
                               'payload': data['payload'],
                               'copies': data['copies']})
                bindings[str(path.relative_to(ROOT))] = sha(path)
                bindings[str(payload.relative_to(ROOT))] = sha(payload)
            assert sorted(covered) == list(range(len(seeds)))
            bindings[str(low_highest.relative_to(ROOT))] = sha(low_highest)
            bindings[str(high_highest.relative_to(ROOT))] = sha(high_highest)
            families.append({'source_radical_degree': low,
                             'target_radical_degree': high,
                             'external_type': label,
                             'copies': len(seeds),
                             'lowering_receipts': inputs,
                             'transformation': 'swap radical and active lists in every payload row; preserve rational coefficient and copy index'})
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-theta8-highgrade-transport-swap-v1',
        'passed': True,
        'families': families,
        'seed_one_step_commutation_checks': checked,
        'proof': ('The external form is unchanged. The Chevalley source lowering '
                  'is the sum of the same spinor lowering on both exterior factors, '
                  'so factor swap commutes with each generator and with every '
                  'path/reduction step. Every high-grade highest seed equals the '
                  'factor swap of its low-grade seed, and all low-grade copies '
                  'have certified transport payloads. Therefore swapping every '
                  'payload row supplies exact high-grade transport without a '
                  'second large lowering run.'),
        'bindings': bindings,
        'boundary': ('Exact abstract external transport recipe for k6 and k7. '
                     'Physical spinor conversion, theta7 target image, transverse '
                     'third-order lift and physical quotient remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'families': len(families), 'copies': sum(x['copies'] for x in families),
                      'checks': checked}))


if __name__ == '__main__':
    main()
