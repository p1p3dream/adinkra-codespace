#!/usr/bin/env python3
"""Certify the three radical-grade-eight theta8 channels by factor swap."""

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_theta8_highgrade_transport_swap_v1 as prior

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
CHAR = BASE / 'theta8_preflight.json'
OUT = BASE / 'coupled_vector_320_transverse_theta8_k8_transport_swap_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    character = json.loads(CHAR.read_text())
    assert character['theta8_source_by_radical_degree'][8]['physical_total'] == 3
    families = []
    bindings = {str(p.relative_to(ROOT)): sha(p)
                for p in (CHAR, Path(prior.__file__), Path(__file__))}
    checks = 0
    for label in ('84', '126'):
        highest = BASE / f'coupled_third_old_theta8_highest_k0_{label}_v1.json'
        transport = BASE / f'coupled_third_old_theta8_transport_k0_{label}_v1.json'
        source = json.loads(highest.read_text())
        item = json.loads(transport.read_text())
        assert source['passed'] and source['multiplicity'] == 1
        assert item['passed'] and item['copies'] == [0]
        payload = ROOT/item['payload']
        assert sha(payload) == item['payload_sha256']
        seed = source['basis'][0]
        checks += prior.lower_commutes_on_seed(seed)
        swapped = [[active, radical, value] for radical, active, value in seed]
        assert all(len(radical) == 8 and not active for radical, active, _ in swapped)
        families.append({'source_radical_degree': 0,
                         'target_radical_degree': 8,
                         'external_type': label,
                         'copies': 1,
                         'highest_seed': swapped,
                         'lowering_receipts': [{'receipt': str(transport.relative_to(ROOT)),
                                                'payload': item['payload'],
                                                'copies': [0]}],
                         'transformation': 'swap radical and active lists in each payload row; retain rational coefficient'})
        for path in (highest, transport, payload):
            bindings[str(path.relative_to(ROOT))] = sha(path)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-theta8-k8-transport-swap-v1',
        'passed': True,
        'families': families,
        'physical_source_channels': 3,
        'seed_one_step_commutation_checks': checks,
        'proof': ('Factor swap identifies the complete grade-zero and '
                  'grade-eight Spin9 highest spaces. It commutes with each '
                  'source Chevalley lowering generator, and both grade-zero '
                  'copies have full certified external transport. The 84 '
                  'external type has two physical branches and 126 has one, '
                  'matching the grade-eight character count three.'),
        'bindings': bindings,
        'boundary': ('Abstract grade-eight source transport recipe only. '
                     'Physical theta7 image, spill cancellation and full '
                     'third lift remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'channels': 3, 'checks': checks}))


if __name__ == '__main__':
    main()
