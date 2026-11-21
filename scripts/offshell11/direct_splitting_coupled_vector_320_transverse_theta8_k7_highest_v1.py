#!/usr/bin/env python3
"""Exact k=7 theta8 highest bases by factor swap from certified k=1."""

import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade24_h3_type768_highest_gate as spin
from direct_splitting_fourform330_d1_320_theta6_highest import sign

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
EXPECTED = {'36': 3, '84': 4, '126': 4}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    reports = {}
    for label, count in EXPECTED.items():
        source_path = BASE / f'coupled_third_old_theta8_highest_k1_{label}_v1.json'
        out = BASE / f'coupled_transverse_theta8_highest_k7_{label}_v1.json'
        assert not out.exists()
        source = json.loads(source_path.read_text())
        assert source['passed'] and source['multiplicity'] == count
        basis = [[[active, radical, value]
                  for radical, active, value in seed]
                 for seed in source['basis']]
        checks = 0
        for seed in basis:
            residual = defaultdict(int)
            for radical, active, value in seed:
                radical, active = tuple(radical), tuple(active)
                assert len(radical) == 7 and len(active) == 1
                for root in range(4):
                    for factor, items in enumerate((radical, active)):
                        for slot, old in enumerate(items):
                            moved = spin.spin_raise(old, root)
                            if moved is None:
                                continue
                            changed = items[:slot] + (moved,) + items[slot+1:]
                            orientation = sign(changed)
                            if not orientation:
                                continue
                            if factor == 0:
                                key = root, tuple(sorted(changed)), active
                            else:
                                key = root, radical, tuple(sorted(changed))
                            residual[key] += value * orientation
                            checks += 1
            assert not any(residual.values())
        report = {
            'schema': 'direct-splitting-coupled-vector-320-theta8-k7-highest-v1',
            'passed': True,
            'radical_degree': 7,
            'external_type': label,
            'multiplicity': len(basis),
            'basis': basis,
            'factor_swap_source': str(source_path.relative_to(ROOT)),
            'factor_swap_source_sha256': sha(source_path),
            'checked_raising_terms': checks,
            'proof': ('Interchange the two 16-spinor factors in the k=1 '
                      'exterior basis. The sum of their raising actions '
                      'commutes with the swap, preserving the complete '
                      'highest-weight kernel and its multiplicity.'),
            'boundary': ('Exact abstract highest basis only. Lowering, '
                         'physical transport, projected theta7 image, '
                         'transverse third-order lift and physical quotient '
                         'remain uncomputed.'),
            'bindings': {str(p.relative_to(ROOT)): sha(p)
                         for p in (source_path, Path(__file__))},
        }
        out.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
        reports[label] = {'receipt': str(out.relative_to(ROOT)),
                          'sha256': sha(out), 'multiplicity': count,
                          'raising_terms': checks}
    print(json.dumps(reports, sort_keys=True))


if __name__ == '__main__':
    main()
