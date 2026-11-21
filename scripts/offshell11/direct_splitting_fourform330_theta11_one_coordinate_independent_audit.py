#!/usr/bin/env python3
"""Independent exact null-momentum residual at one theta-eleven target cell."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRODUCER = BASE / 'theta11_19term_momentum_residual_probe.json'
OUT = BASE / 'theta11_19term_one_coordinate_independent_audit.json'
GROUPS = ('k0_84p', 'k1_36', 'k1_126', 'k2_84n')


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def multiply(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def main():
    producer = json.loads(PRODUCER.read_text())
    a, alpha, target, expected_re, expected_im = producer['first_nonzero']
    assert (a, alpha, target, expected_re, expected_im) == (7, 0, 4165926913, 0, 5_875_200)
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6], *h]
    momentum = c @ g[1]
    paction = [(beta, rho, int(momentum[beta, rho]))
               for beta in range(32) for rho in range(32) if momentum[beta, rho]]
    assert len(paction) == 16
    assert all(beta >= 16 and rho >= 16 for beta, rho, _ in paction)
    direct = sextic.projected_actions(gamma, c, [1, -1] + [1]*9,
                                      [c @ x @ (-c) for x in gamma])
    forms = list(itertools.combinations(range(11), 4))
    query = {}
    for beta, rho, sign_p in paction:
        if not (target >> rho & 1):
            continue
        source_mask = target ^ (1 << rho)
        sign_ext = -1 if (source_mask & ((1 << rho) - 1)).bit_count() & 1 else 1
        for form_index, form in enumerate(forms):
            for aa, aa_alpha, coefficient in direct[form][beta]:
                if (aa, aa_alpha) != (a, alpha):
                    continue
                value = bridge.gaussian(coefficient)
                if value != (0, 0):
                    old = query.get((form_index, source_mask), (0, 0))
                    query[(form_index, source_mask)] = (
                        old[0] + sign_ext * sign_p * value[0],
                        old[1] + sign_ext * sign_p * value[1])
    assert query
    total = [0, 0]
    hits = 0
    first = None
    hashes = {str(PRODUCER.relative_to(ROOT)): sha(PRODUCER)}
    for group in GROUPS:
        path = BASE / f'theta10_19term_physical_{group}.bin'
        with path.open('rb') as handle:
            assert handle.read(8) == b'TH10PHY1'
            count, = struct.unpack('<Q', handle.read(8))
            while count:
                n = min(count, 1 << 17)
                raw = handle.read(16 * n)
                assert len(raw) == 16*n
                for form, mask, real, imag in struct.iter_unpack('<IIii', raw):
                    action = query.get((form, mask))
                    if action is None:
                        continue
                    vr, vi = multiply((real, imag), action)
                    total[0] += vr
                    total[1] += vi
                    hits += 1
                    if first is None and (vr or vi):
                        first = {'form': form, 'mask': mask,
                                 'source': [real, imag], 'action': action,
                                 'contribution': [vr, vi]}
                count -= n
            assert handle.read(1) == b''
        hashes[str(path.relative_to(ROOT))] = sha(path)
    assert total == [expected_re, expected_im]
    assert first and hits
    report = {'schema': 'direct-splitting-fourform330-theta11-one-coordinate-independent-audit-v1',
              'passed': True, 'target': [a, alpha, target],
              'value': total, 'query_source_keys': len(query),
              'source_action_hits': hits, 'first_contributing_record': first,
              'momentum_active_entries': len(paction),
              'scope': 'One exact nonzero null-momentum residual coordinate from direct CΓp, projected action, and all physical source records. A theta12 correction may still cancel it; no lift obstruction is claimed.',
              'input_sha256': hashes}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
