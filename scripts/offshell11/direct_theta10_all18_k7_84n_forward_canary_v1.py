#!/usr/bin/env python3
"""Original-forward momentum ABI cell for free34, free35 or free36."""

import argparse
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import shutil
import sys

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta10_k3_126_batch as batch
import direct_splitting_fourform330_d1_320_theta12_six_full_j7_j10_mod_v1 as full
import direct_theta12_missing159_copy0_forward_canary_v1 as forward


def q(value):
    return Fraction(*value) if isinstance(value, list) else Fraction(value)


def pair(value):
    return [value.numerator, value.denominator]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def source_weights(relation, free):
    result = defaultdict(Fraction)
    for index, outer in relation['fifty_joint_relations'][free]:
        if index < 249:
            continue
        for source_index, inner in relation['p0_kernel_vectors'][index - 249]:
            label = tuple(relation['source_labels'][source_index])
            if label[0] == 7:
                result[label] += q(outer) * q(inner)
    return {label: value for label, value in result.items() if value}


def momentum_query(target, inverse_action, covectors, paction):
    result = defaultdict(lambda: [0, 0])
    mask = target['physical_mask']
    for copy, sign in target['w_covectors']:
        for flat, wr, wi in covectors[target['target_type']][copy]:
            a, alpha = divmod(flat, 32)
            for rho, (beta, psign) in paction.items():
                if not (mask >> rho & 1):
                    continue
                source_mask = mask ^ (1 << rho)
                orientation = -1 if (source_mask & ((1 << rho) - 1)).bit_count() & 1 else 1
                for form, ar, ai in inverse_action[a, alpha, beta]:
                    re = sign * orientation * psign * (wr * ar - wi * ai)
                    im = sign * orientation * psign * (wr * ai + wi * ar)
                    current = result[source_mask, form]
                    current[0] += re
                    current[1] += im
    return {(mask, form): tuple(value) for (mask, form), value in result.items()
            if value[0] or value[1]}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--free', type=int, choices=(34, 35, 36), required=True)
    args = parser.parse_args()
    assert shutil.disk_usage(ROOT).free >= 15 * 2**30
    relation_path = BASE / 'theta10_j0123_lift_relation_basis.json'
    highest_path = BASE / 'theta10_source_highest_k7_84.json'
    response_path = BASE / 'theta12_all18_complete_source_response_v1.json'
    pre_path = BASE / 'theta12_lift_preflight.json'
    relation = json.loads(relation_path.read_text())
    highest = json.loads(highest_path.read_text())
    response = json.loads(response_path.read_text())
    pre = json.loads(pre_path.read_text())
    assert all(item['passed'] for item in (relation, highest, response, pre))
    weights = source_weights(relation, args.free)
    assert all((degree, typ, branch) == (7, '84', '84n')
               for degree, typ, branch, copy in weights)
    seed_coefficients = defaultdict(Fraction)
    for (degree, typ, branch, copy), weight in weights.items():
        for radical, active, coefficient in highest['basis'][copy]:
            seed_coefficients[tuple(radical), tuple(active)] += weight * q(coefficient)
    seed = [[list(radical), list(active), coefficient]
            for (radical, active), coefficient in sorted(seed_coefficients.items())
            if coefficient]
    assert seed
    summary, transport = batch.lowering.transport('84', [
        {'radical_degree': 7, 'copy': args.free, 'seed': seed}])
    g, c, _ = batch.scalar.frame()
    phase = json.loads(batch.PHASE.read_text())['abstract_spinor_phase_from_physical']
    spinor = batch.image.spinor_maps(g, c, phase, batch.cd.charge_dual())
    target = full.targets(7, spinor)[0]
    _, inverse_action = batch.probe.actions()
    covectors = json.loads(batch.W.read_text())['highest_covectors']
    covectors = {typ: table['covector_rows'] for typ, table in covectors.items()}
    paction = {rho: (beta, sign)
               for beta, rho, sign in pre['momentum_active_spinor_entries']}
    query = momentum_query(target, inverse_action, covectors, paction)
    external = forward.physical_form_rows('84', '84n')
    value = [Fraction(0), Fraction(0)]
    records = hits = 0
    mutation = None
    for ext, copies in enumerate(transport):
        for radical, active, numerator, denominator in copies[0]:
            records += 1
            mask, spin_phase = batch.pair.mapped_mask(radical, active, spinor)
            for form, fr, fi in external[ext]:
                action = query.get((mask, form))
                if action is None:
                    continue
                re, im = forward.multiply(spin_phase, (fr, fi))
                re, im = forward.multiply((re, im), action)
                contribution = (Fraction(numerator * re, denominator),
                                Fraction(numerator * im, denominator))
                value[0] += contribution[0]
                value[1] += contribution[1]
                hits += 1
                if mutation is None and (contribution[0] or contribution[1]):
                    mutation = {'external': ext, 'source_record':
                                [radical, active, numerator, denominator],
                                'doubling_delta': [pair(item) for item in contribution]}
    assert records == summary['support_by_copy'][0]
    expected = [q(item) for item in response['new_k7_84n_j7_rows'][str(args.free)][:2]]
    assert value == expected and hits and mutation
    receipt = {'schema': 'strict330-all18-k7-84n-original-forward-cell-v1',
               'passed': True, 'free_source_label': args.free,
               'source_highest_combined_terms': len(seed),
               'source_highest_copies': len(weights),
               'physical_transport_records': records,
               'target': {'grade': 7, 'row': 0},
               'value': [pair(item) for item in value],
               'action_hits': hits,
               'one_record_doubling_mutation': mutation,
               'scope': 'One full original-forward Hodge/R-J/projected momentum action cell for the weighted k7/84n source component of a saved selected-kernel line. The lower theta12 corrections in this line have radical degree at most four and do not reach j7. This is an ABI canary, not complete full-target source verification.',
               'bindings': {str(path.relative_to(ROOT)): digest(path)
                            for path in (relation_path, highest_path,
                                         response_path, pre_path, batch.W,
                                         batch.PHASE, batch.probe.ACTIONS,
                                         Path(__file__))}}
    output = BASE / f'theta12_all18_free{args.free}_k7_84n_forward_canary_v1.json'
    assert not output.exists()
    output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(output.relative_to(ROOT), digest(output), value, records, hits, flush=True)


if __name__ == '__main__':
    main()
