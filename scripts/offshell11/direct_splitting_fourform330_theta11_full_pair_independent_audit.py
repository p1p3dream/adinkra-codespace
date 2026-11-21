#!/usr/bin/env python3
"""Independent all-sector theta-eleven target pairing and fixed residual replay."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge
from direct_splitting_fourform330_theta11_j2_pair_independent_audit import (
    gaussian, mul, records)

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta11_full_j012_pair_independent_audit.json'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
W320 = BASE / 'theta9_w320_physical_highest.json'
SOURCES = tuple(BASE / f'theta10_19term_physical_{group}.bin'
                for group in ('k0_84p', 'k1_36', 'k1_126', 'k2_84n'))


def sha(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def mask_and_phase(radical, active, spin, j):
    values = [spin[0][i] for i in radical] + [spin[1][i] for i in active]
    labels = [i for i, _ in values]
    assert len(labels) == len(set(labels)) == 11
    phase = (-1 if sum(labels[i] > labels[l] for i in range(11)
                       for l in range(i+1, 11)) & 1 else 1, 0)
    for _, value in values:
        phase = mul(phase, value)
    mask = sum(1 << i for i in labels)
    assert (mask & 65535).bit_count() == j
    return mask, phase


def main():
    g, c, h = scalar.frame()
    phase = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    spin = bridge.spinor_maps(g, c, phase, charge.charge_dual())
    W = json.loads(W320.read_text())
    assert W['passed']
    metric = [1, -1] + [1]*9
    B = np.kron(np.diag(metric), -c)
    gamma = [g[1]+g[6], g[1]-g[6], *h]
    action = sextic.projected_actions(gamma, c, metric,
                                      [c @ x @ (-c) for x in gamma])
    inverse = defaultdict(list)
    for form_id, form in enumerate(itertools.combinations(range(11), 4)):
        for beta, entries in enumerate(action[form]):
            for a, alpha, value in entries:
                v = gaussian(value)
                if v != (0, 0):
                    inverse[a, alpha, beta].append((form_id, v))
    momentum = c @ g[1]
    paction = [(beta, rho, int(momentum[beta, rho]))
               for beta in range(32) for rho in range(32) if momentum[beta, rho]]
    assert len(paction) == 16
    query = defaultdict(list)
    summaries = {}
    expected_all = []
    row_id = 0
    hashes = {str(path.relative_to(ROOT)): sha(path) for path in (PHASE, W320, *SOURCES)}
    for j in range(3):
        for typ in ('16', '128'):
            pair_path = BASE / f'theta11_pair_j{j}_{typ}.json'
            if not pair_path.exists():
                assert j == 0 and typ == '16'
                continue
            highest_path = BASE / f'theta11_target_highest_fast_j{j}_{typ}.json'
            if not highest_path.exists():
                highest_path = BASE / f'theta11_target_highest_j{j}_{typ}.json'
            pair = json.loads(pair_path.read_text())
            highest = json.loads(highest_path.read_text())
            assert pair['passed'] and highest['passed']
            d = highest['multiplicity']
            assert d == highest['weight_columns'] - highest['rank']
            owners = defaultdict(list)
            for copy, seed in enumerate(highest['basis']):
                for radical, active, coefficient in seed:
                    owners[tuple(radical),tuple(active)].append((copy,coefficient))
            pivots = []
            diagonal = 1
            for copy in range(d):
                candidates = [(abs(entries[0][1]), key, entries[0][1])
                              for key, entries in owners.items()
                              if len(entries) == 1 and entries[0][0] == copy]
                assert candidates
                _, (radical, active), coefficient = min(candidates)
                mask, spin_phase = mask_and_phase(radical, active, spin, j)
                pivots.append((radical, active, coefficient, mask, spin_phase))
                diagonal *= coefficient
                claimed = pair['exterior_pivot_rows'][copy]
                assert (radical,active,coefficient,mask,spin_phase) == (
                    tuple(claimed['radical']),tuple(claimed['active']),
                    claimed['abstract_coefficient'],claimed['physical_mask'],
                    tuple(claimed['physical_phase']))
            assert len({item[3] for item in pivots}) == d
            assert diagonal == pair['exterior_pivot_minor_diagonal_product']
            covectors = []
            for index in W['blocks'][typ]['selected_independent_seed_indices']:
                vector = np.zeros(352, dtype=complex)
                for a, alpha, real, imag in W['blocks'][typ]['projected_basis_sparse'][index]:
                    vector[a*32+alpha] = complex(real, imag)
                covectors.append([(flat, gaussian(value))
                                  for flat,value in enumerate(vector@B) if value])
            assert len(covectors) == (4 if typ == '16' else 2)
            start = row_id
            for covector in covectors:
                for _,_,_, target, _ in pivots:
                    for flat, wr in covector:
                        a, alpha = divmod(flat, 32)
                        for beta, rho, psign in paction:
                            if not (target >> rho & 1):
                                continue
                            source_mask = target ^ (1 << rho)
                            sign = -1 if (source_mask & ((1 << rho)-1)).bit_count() & 1 else 1
                            for form, ar in inverse[a,alpha,beta]:
                                value = mul(wr, ar)
                                value = (sign*psign*value[0], sign*psign*value[1])
                                if value != (0, 0):
                                    query[form,source_mask].append((row_id,value))
                    row_id += 1
            assert row_id-start == pair['paired_invariant_target_dimension']
            expected_all.extend(pair['projected_momentum_values'])
            summaries[f'{j}:{typ}'] = {'coordinates': row_id-start,
                                      'exterior_copies': d, 'pivot_product': diagonal,
                                      'nonzero_expected': pair['nonzero_projected_rows']}
            hashes[str(pair_path.relative_to(ROOT))] = sha(pair_path)
            hashes[str(highest_path.relative_to(ROOT))] = sha(highest_path)
    assert row_id == 80
    values = [[0,0] for _ in range(80)]
    source_records = hits = 0
    for path in SOURCES:
        for form, mask, real, imag in records(path):
            for row, factor in query.get((form,mask), ()):
                x = mul((real,imag),factor)
                values[row][0] += x[0]
                values[row][1] += x[1]
                hits += 1
            source_records += 1
    assert source_records == 37_414_272
    assert values == expected_all
    assert sum(any(value) for value in values) == 24
    report = {'schema': 'direct-splitting-fourform330-theta11-full-j012-pair-independent-audit-v1',
              'passed': True, 'invariant_target_coordinates': 80,
              'physical_source_records': source_records, 'direct_action_hits': hits,
              'nonzero_defect_coordinates': 24,
              'sectors': summaries,
              'scope': 'All necessary theta11 j0..2 invariant target pairings are nondegenerate by exact singleton exterior pivots and W320 B covectors, with direct gamma/CΓp fixed-source residual on all80 coordinates. Theta12 correction source image remains separate.',
              'input_sha256': hashes}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
