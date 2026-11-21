#!/usr/bin/env python3
"""Independent exact theta-eleven j2 invariant pairing in both spinor types."""
from __future__ import annotations

import hashlib
import itertools
import json
import struct
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta11_pair_j2_16_128_independent_audit.json'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
W320 = BASE / 'theta9_w320_physical_highest.json'
SOURCE = tuple(BASE / f'theta10_19term_physical_{group}.bin'
               for group in ('k0_84p', 'k1_36', 'k1_126', 'k2_84n'))


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def gaussian(value):
    real, imag = int(round(value.real)), int(round(value.imag))
    assert value == complex(real, imag)
    return real, imag


def mul(a, b):
    return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def physical_mask(radical, active, spin):
    mapped = [spin[0][i] for i in radical] + [spin[1][i] for i in active]
    labels = [i for i, _ in mapped]
    assert len(set(labels)) == 11
    inversion = sum(labels[i] > labels[j] for i in range(11) for j in range(i + 1, 11))
    phase = (-1 if inversion & 1 else 1, 0)
    for _, value in mapped:
        phase = mul(phase, value)
    mask = sum(1 << i for i in labels)
    assert mask.bit_count() == 11 and (mask & 65535).bit_count() == 2
    return mask, phase


def records(path):
    with path.open('rb') as handle:
        assert handle.read(8) == b'TH10PHY1'
        count, = struct.unpack('<Q', handle.read(8))
        while count:
            n = min(count, 1 << 17)
            raw = handle.read(16 * n)
            assert len(raw) == 16 * n
            yield from struct.iter_unpack('<IIii', raw)
            count -= n
        assert handle.read(1) == b''


def main():
    g, c, h = scalar.frame()
    phase = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    spin = bridge.spinor_maps(g, c, phase, charge.charge_dual())
    metric = [1, -1] + [1]*9
    B = np.kron(np.diag(metric), -c)
    W = json.loads(W320.read_text())
    assert W['passed']
    gamma = [g[1] + g[6], g[1] - g[6], *h]
    direct = sextic.projected_actions(gamma, c, metric,
                                      [c @ x @ (-c) for x in gamma])
    inverse = defaultdict(list)
    for form_id, form in enumerate(itertools.combinations(range(11), 4)):
        for beta, actions in enumerate(direct[form]):
            for a, alpha, value in actions:
                x = gaussian(value)
                if x != (0, 0):
                    inverse[a, alpha, beta].append((form_id, x))
    momentum = c @ g[1]
    paction = [(beta, rho, int(momentum[beta, rho]))
               for beta in range(32) for rho in range(32) if momentum[beta, rho]]
    assert len(paction) == 16
    query = defaultdict(list)
    summaries = {}
    bindings = {str(path.relative_to(ROOT)): sha(path) for path in (PHASE, W320, *SOURCE)}
    total_rows = 0
    for typ in ('16', '128'):
        pair_path = BASE / f'theta11_pair_j2_{typ}.json'
        highest_path = BASE / f'theta11_target_highest_fast_j2_{typ}.json'
        pair = json.loads(pair_path.read_text())
        highest = json.loads(highest_path.read_text())
        assert pair['passed'] and highest['passed']
        d = highest['multiplicity']
        assert highest['weight_columns'] - highest['rank'] == d
        assert highest['exact_raising_residual']
        owner = defaultdict(list)
        for copy, seed in enumerate(highest['basis']):
            for radical, active, coeff in seed:
                owner[tuple(radical), tuple(active)].append((copy, coeff))
        pivots = []
        product = 1
        for copy in range(d):
            choices = [(abs(entries[0][1]), key, entries[0][1])
                       for key, entries in owner.items()
                       if len(entries) == 1 and entries[0][0] == copy]
            assert choices
            _, (radical, active), coefficient = min(choices)
            mask, factor = physical_mask(radical, active, spin)
            pivots.append((radical, active, coefficient, mask, factor))
            product *= coefficient
            expected = pair['exterior_pivot_rows'][copy]
            assert (radical, active, coefficient, mask, factor) == (
                tuple(expected['radical']), tuple(expected['active']),
                expected['abstract_coefficient'], expected['physical_mask'],
                tuple(expected['physical_phase']))
        assert len({row[3] for row in pivots}) == d
        assert product == pair['exterior_pivot_minor_diagonal_product']
        covectors = []
        for index in W['blocks'][typ]['selected_independent_seed_indices']:
            vector = np.zeros(352, dtype=complex)
            for a, alpha, real, imag in W['blocks'][typ]['projected_basis_sparse'][index]:
                vector[a*32 + alpha] = complex(real, imag)
            covectors.append([(i, gaussian(value)) for i, value in enumerate(vector @ B) if value])
        expected_copies = 4 if typ == '16' else 2
        assert len(covectors) == expected_copies
        start = total_rows
        for spin_copy, covector in enumerate(covectors):
            for ext_copy, (_, _, _, target, _) in enumerate(pivots):
                row_id = total_rows + spin_copy * d + ext_copy
                for flat, wr in covector:
                    a, alpha = divmod(flat, 32)
                    for beta, rho, p_sign in paction:
                        if not (target >> rho & 1):
                            continue
                        source_mask = target ^ (1 << rho)
                        sign = -1 if (source_mask & ((1 << rho) - 1)).bit_count() & 1 else 1
                        for form, ar in inverse[a, alpha, beta]:
                            factor = mul(wr, ar)
                            factor = (sign * p_sign * factor[0],
                                      sign * p_sign * factor[1])
                            if factor != (0, 0):
                                query[form, source_mask].append((row_id, factor))
        total_rows += expected_copies * d
        summaries[typ] = {'highest_copies': d, 'weight_columns': highest['weight_columns'],
                          'raising_rank': highest['rank'], 'paired_coordinates': total_rows - start,
                          'pivot_product': product,
                          'expected_values': pair['projected_momentum_values']}
        bindings[str(pair_path.relative_to(ROOT))] = sha(pair_path)
        bindings[str(highest_path.relative_to(ROOT))] = sha(highest_path)
    assert total_rows == 60
    values = [[0, 0] for _ in range(total_rows)]
    count = hits = 0
    for path in SOURCE:
        for form, mask, real, imag in records(path):
            for row, action in query.get((form, mask), ()):
                x = mul((real, imag), action)
                values[row][0] += x[0]
                values[row][1] += x[1]
                hits += 1
            count += 1
    assert count == 37_414_272
    assert values[:28] == summaries['16']['expected_values']
    assert values[28:] == summaries['128']['expected_values']
    assert sum(any(value) for value in values[:28]) == 14
    assert all(value == [0, 0] for value in values[28:])
    report = {'schema': 'direct-splitting-fourform330-theta11-j2-pair-independent-audit-v1',
              'passed': True, 'physical_source_records': count,
              'source_action_hits': hits, 'target_dimensions': {'16': 28, '128': 32},
              'j2_type16_nonzero': 14, 'j2_type128_all_zero': True,
              'first_type16_value': values[0],
              'scope': 'Complete j2 type16 and type128 invariant target pairing and fixed degree-ten null-momentum residual from direct gamma action and all physical source records. Other target sectors and theta12 correction image remain separate.',
              'input_sha256': bindings}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
