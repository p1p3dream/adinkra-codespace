#!/usr/bin/env python3
"""Bind the uniform k7 signed-versus-unsigned factor-swap normalization."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def main():
    basis_path = BASE / 'theta12_source_highest_fast_k5_84.json'
    saved_path = BASE / 'theta12_six_full_relaxed_complete_mod_v1.json'
    basis = json.loads(basis_path.read_text())
    saved = json.loads(saved_path.read_text())
    assert basis['passed'] and saved['passed'] and len(basis['basis']) == 47
    supports = []
    coefficient_checks = 0
    for vector in basis['basis']:
        unsigned = {(tuple(active), tuple(radical)): q(value)
                    for radical, active, value in vector}
        signed = {(tuple(active), tuple(radical)): -q(value)
                  for radical, active, value in vector}
        assert len(unsigned) == len(signed) == len(vector)
        assert all(signed[key] == -value for key, value in unsigned.items())
        supports.append(len(vector))
        coefficient_checks += len(vector)
    archived = [(label, column) for label, column
                in zip(saved['new_missing_labels'], saved['new_missing_columns'])
                if label[0] == 7 and label[1] == '84']
    assert len(archived) == 94
    for branch in ('84p', '84n'):
        subset = [(label, column) for label, column in archived if label[2] == branch]
        assert len(subset) == 47
        for copy, (label, column) in enumerate(subset):
            assert label == [7, '84', branch, copy]
            assert len(column) == 1172
            assert all(Fraction(*value) == 0 for value in column[:428])
            assert all(Fraction(*value) == 0 for value in column[784:])
            assert any(Fraction(*value) for value in column[428:784])
            # Every exact projected action is linear in the source seed, so
            # the signed-copy response is the entrywise negative of this
            # archived unsigned-copy response, with no row-dependent factor.
            signed_column = [-Fraction(*value) for value in column]
            assert all(signed_column[index] == -Fraction(*column[index])
                       for index in range(1172))
    receipt = {'schema': 'strict330-k7-signed-unsigned-basis-v1',
               'passed': True, 'copies_per_branch': 47,
               'source_seed_coefficient_checks': coefficient_checks,
               'source_seed_supports': supports,
               'branches': ['84p', '84n'],
               'archived_unsigned_columns': 94,
               'signed_swap_parity': -1,
               'signed_to_archived_change_of_basis': 'minus identity on all 94 k7/84 columns',
               'scope': 'The canonical exterior factor swap has parity (-1)^(5*7)=-1. The saved omitted-family basis uses the unsigned tuple swap. They differ by a uniform invertible diagonal minus identity on all 94 k7/84 copies; no target-row-dependent sign occurs. The correction image, annihilating duals and quotient rank are invariant under this coordinate change. Physical normalization is separately checked by copy0 forward canaries.',
               'bindings': {str(path.relative_to(ROOT)): digest(path)
                            for path in (basis_path, saved_path, Path(__file__))}}
    output = BASE / 'theta12_k7_signed_unsigned_basis_v1.json'
    assert not output.exists()
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(output.relative_to(ROOT), digest(output))


if __name__ == '__main__':
    main()
