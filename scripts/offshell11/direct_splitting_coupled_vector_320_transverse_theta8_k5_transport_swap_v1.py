#!/usr/bin/env python3
"""Certify complete theta8 grade-five transport by factor swap from grade three."""

import glob
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_theta8_highgrade_transport_swap_v1 as prior

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'coupled_vector_320_transverse_theta8_k5_transport_swap_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    inputs = []
    bindings = {str(Path(__file__).relative_to(ROOT)): sha(Path(__file__)),
                str(Path(prior.__file__).relative_to(ROOT)): sha(Path(prior.__file__))}
    checks = 0
    for label in ('36', '84', '126'):
        low = BASE / f'theta8_highest_k3_{label}.json'
        high = BASE / f'theta8_highest_k5_{label}.json'
        a, b = json.loads(low.read_text()), json.loads(high.read_text())
        assert a['passed'] and b['passed']
        assert b['basis'] == [[[active, radical, value]
                               for radical, active, value in seed]
                              for seed in a['basis']]
        checks += sum(prior.lower_commutes_on_seed(seed) for seed in a['basis'])
        receipts = [Path(x) for x in sorted(glob.glob(
            str(BASE / f'theta8_transport_k3_{label}_*.json')))]
        receipts = [path for path in receipts if not json.loads(path.read_text()).get(
            'skipped_by_structural_support')]
        if label == '84':
            receipts.append(BASE / 'coupled_transverse_theta8_k3_84_missing_transport_v1.json')
        covered = []
        parts = []
        for path in receipts:
            item = json.loads(path.read_text())
            assert item['passed'] and not item.get('skipped_by_structural_support')
            payload = ROOT / item['payload']
            assert sha(payload) == item['payload_sha256']
            covered.extend(item['copies'])
            parts.append({'receipt': str(path.relative_to(ROOT)),
                          'payload': item['payload'], 'copies': item['copies']})
            bindings[str(path.relative_to(ROOT))] = sha(path)
            bindings[str(payload.relative_to(ROOT))] = sha(payload)
        assert sorted(covered) == list(range(len(a['basis'])))
        bindings[str(low.relative_to(ROOT))] = sha(low)
        bindings[str(high.relative_to(ROOT))] = sha(high)
        inputs.append({'external_type': label, 'copies': len(a['basis']),
                       'source_radical_degree': 3, 'target_radical_degree': 5,
                       'lowering_receipts': parts,
                       'transformation': 'swap radical and active lists in each payload row; retain rational coefficient and copy index'})
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-theta8-k5-transport-swap-v1',
        'passed': True,
        'families': inputs,
        'seed_one_step_commutation_checks': checks,
        'proof': ('All grade-five highest seeds are termwise factor swaps of '
                  'the complete grade-three basis. Source Chevalley lowering '
                  'commutes with factor swap, so the certified grade-three '
                  'transport payloads give exact grade-five transport after '
                  'swapping the two spinor exterior lists in every row.'),
        'bindings': bindings,
        'boundary': ('Abstract grade-five transport recipe only. Physical '
                     'theta7 image and transverse third-order lift are separate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'copies': sum(x['copies'] for x in inputs), 'checks': checks}))


if __name__ == '__main__':
    main()
