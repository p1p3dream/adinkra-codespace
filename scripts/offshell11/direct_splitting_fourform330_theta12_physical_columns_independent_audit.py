#!/usr/bin/env python3
"""Independent direct-forward physical canaries for two theta12 correction channels."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
OUT = BASE / 'theta12_k3_126_84p_copy0_physical_independent_audit.json'
PHASE = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
W320 = BASE / 'theta9_w320_physical_highest.json'
CHANNELS = (('126', '126'), ('84', '84p'))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(z):
    a, b = int(round(z.real)), int(round(z.imag))
    assert z == complex(a, b)
    return a, b


def mul(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def orient(items):
    if len(set(items)) != len(items):
        return 0
    return -1 if sum(items[i] > items[j] for i in range(len(items))
                     for j in range(i+1, len(items))) & 1 else 1


def external_rows(label, branch):
    degree = {'126': 4, '84': 3}[label]
    ext = list(itertools.combinations(range(9), degree))
    idx = {item: i for i, item in enumerate(ext)}
    form_id = {item: i for i, item in enumerate(itertools.combinations(range(11), 4))}
    rows = [None]*len(ext)
    nonself = 0
    for physical in ext:
        opposite = tuple(sorted(8-i for i in physical))
        gram = (-1 if degree*(degree-1)//2 & 1 else 1)
        for i in physical:
            gram *= 4 if i == 4 else 2
        assert 32 % gram == 0
        metric = 32//gram
        source_index = idx[opposite]
        assert rows[source_index] is None
        values = defaultdict(lambda: (0, 0))
        for selection in itertools.product(*(adapter.vector_numerators(i) for i in physical)):
            axes = tuple(2+a for a, _ in selection)
            coefficient = 1
            for _, number in selection:
                coefficient *= number
            if branch == '126':
                options = ((axes, 2),)
            elif branch == '84p':
                options = (((0,)+axes, 1), ((1,)+axes, 1))
            else:
                assert branch == '84n'
                options = (((0,)+axes, 1), ((1,)+axes, -1))
            for cartesian, scale in options:
                sign = orient(cartesian)
                if not sign:
                    continue
                form = form_id[tuple(sorted(cartesian))]
                value = gaussian(metric*coefficient*scale*sign)
                old = values[form]
                values[form] = (old[0]+value[0], old[1]+value[1])
        rows[source_index] = [(form, value) for form, value in values.items()
                              if value != (0, 0)]
        nonself += opposite != physical
    assert all(row is not None for row in rows)
    return rows, nonself


def query_map(g, c, h, maps, W):
    gamma = [g[1]+g[6], g[1]-g[6], *h]
    metric = [1, -1] + [1]*9
    action = sextic.projected_actions(gamma, c, metric,
                                      [c @ x @ (-c) for x in gamma])
    inverse = defaultdict(list)
    for formid, form in enumerate(itertools.combinations(range(11), 4)):
        for beta, entries in enumerate(action[form]):
            for a, alpha, value in entries:
                v = gaussian(value)
                if v != (0, 0):
                    inverse[a, alpha, beta].append((formid, v))
    B = np.kron(np.diag(metric), -c)
    query = defaultdict(list)
    blocks = {}
    row_id = 0
    hashes = {}
    for typ in ('16', '128'):
        path = BASE / f'theta11_pair_j2_{typ}.json'
        pair = json.loads(path.read_text())
        assert pair['passed']
        selected = W['blocks'][typ]['selected_independent_seed_indices']
        covectors = []
        for index in selected:
            vector = np.zeros(352, dtype=complex)
            for a, alpha, re, im in W['blocks'][typ]['projected_basis_sparse'][index]:
                vector[a*32+alpha] = complex(re, im)
            covectors.append([(flat, gaussian(value)) for flat, value in enumerate(vector@B)
                              if value])
        start = row_id
        for covector in covectors:
            for pivot in pair['exterior_pivot_rows']:
                tmask = pivot['physical_mask']
                for flat, wr in covector:
                    a, alpha = divmod(flat, 32)
                    for beta in range(32):
                        if tmask >> beta & 1:
                            continue
                        smask = tmask | (1 << beta)
                        sign = -1 if (smask & ((1 << beta)-1)).bit_count() & 1 else 1
                        for form, ar in inverse[a, alpha, beta]:
                            value = mul(wr, ar)
                            value = sign*value[0], sign*value[1]
                            if value != (0, 0):
                                query[form, smask].append((row_id, value))
                row_id += 1
        blocks[typ] = (start, row_id)
        hashes[str(path.relative_to(ROOT))] = sha(path)
    assert row_id == 60 and blocks == {'16': (0, 28), '128': (28, 60)}
    return query, blocks, hashes


def main():
    g, c, h = scalar.frame()
    phase = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    maps = bridge.spinor_maps(g, c, phase, charge.charge_dual())
    W = json.loads(W320.read_text())
    assert W['passed']
    query, blocks, hashes = query_map(g, c, h, maps, W)
    hashes[str(PHASE.relative_to(ROOT))] = sha(PHASE)
    hashes[str(W320.relative_to(ROOT))] = sha(W320)
    results = {}
    for label, branch in CHANNELS:
        highest_path = BASE / f'theta12_source_highest_fast_k3_{label}.json'
        if not highest_path.exists():
            highest_path = BASE / f'theta12_source_highest_k3_{label}.json'
        highest = json.loads(highest_path.read_text())
        assert highest['passed']
        _, transported = lowering.transport(label, [{'radical_degree': 3, 'copy': 0,
                                                     'seed': highest['basis'][0]}])
        external, nonself = external_rows(label, branch)
        assert len(transported) == len(external)
        values = [[Fraction(0), Fraction(0)] for _ in range(60)]
        records = matched = hits = 0
        first = None
        for extid, copies in enumerate(transported):
            for radical, active, numerator, denominator in copies[0]:
                records += 1
                mapped = [maps[0][i] for i in radical] + [maps[1][i] for i in active]
                labels = [i for i, _ in mapped]
                sign = orient(labels)
                assert sign
                spin_phase = (sign, 0)
                for _, value in mapped:
                    spin_phase = mul(spin_phase, value)
                mask = sum(1 << i for i in labels)
                if not any((form, mask) in query for form, _ in external[extid]):
                    continue
                matched += 1
                for form, form_phase in external[extid]:
                    for row, action in query.get((form, mask), ()):
                        x = mul(mul(spin_phase, form_phase), action)
                        values[row][0] += Fraction(numerator*x[0], denominator)
                        values[row][1] += Fraction(numerator*x[1], denominator)
                        hits += 1
                        if first is None and x != (0, 0):
                            first = {'external_index': extid, 'radical': radical,
                                     'active': active, 'row': row,
                                     'unit_numerator_delta': x}
        for typ in ('16', '128'):
            path = BASE / f'theta12_adjoint_k3_{branch}_j2_{typ}.json'
            adj = json.loads(path.read_text())
            assert adj['passed']
            start, end = blocks[typ]
            expected = [[Fraction(*part) for part in pair]
                        for pair in adj['projected_d0_values_rational_pairs'][0]]
            assert values[start:end] == expected
            hashes[str(path.relative_to(ROOT))] = sha(path)
        direct_type = '16' if branch == '126' else '128'
        direct_path = BASE / f'theta12_direct_k3_{branch}_copy0_j2_{direct_type}.json'
        direct_data = json.loads(direct_path.read_text())
        assert direct_data['passed'] and direct_data['source_records_checked'] == records
        start, end = blocks[direct_type]
        direct_expected = [[Fraction(*part) for part in pair]
                           for pair in direct_data['projected_d0_values_rational_pairs']]
        assert values[start:end] == direct_expected
        hashes[str(direct_path.relative_to(ROOT))] = sha(direct_path)
        hashes[str(highest_path.relative_to(ROOT))] = sha(highest_path)
        results[branch] = {'abstract_records': records, 'matched_source_masks': matched,
                           'direct_action_hits': hits, 'nonself_hodge_pairs': nonself,
                           'first_nonzero_unit_mutation': first,
                           'all_60_paired_coordinates_match': True,
                           'nonzero_coordinates': sum(any(pair) for pair in values)}
        print(branch, records, matched, hits, flush=True)
    report = {'schema': 'direct-splitting-fourform330-theta12-k3-physical-columns-independent-audit-v1',
              'passed': True, 'channels': results,
              'scope': 'Independent direct physical transport and projected-D pairing for k3/type126/copy0 and k3/type84p/copy0 on all j2 type16/128 invariant coordinates. Uses exact highest lowering, manual Hodge-paired external forms, R·J spinor map and gamma action. This validates two columns, not all120.',
              'input_sha256': hashes}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
