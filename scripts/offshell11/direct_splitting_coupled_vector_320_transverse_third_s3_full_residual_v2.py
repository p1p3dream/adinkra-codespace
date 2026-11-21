#!/usr/bin/env python3
"""Record the full theta7 residual after the selected transverse s^3 correction."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lower6
import direct_splitting_fourform330_d1_320_theta4_lowering as lower8
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SECOND = BASE/'coupled_vector_320_transverse_pure_second_exact_v1.json'
THIRD = BASE/'coupled_vector_320_transverse_third_s3_old_exact_v1.json'
SWAP = BASE/'coupled_vector_320_transverse_theta8_highgrade_transport_swap_v1.json'
DEFECT_BOUND = BASE/'coupled_vector_320_transverse_third_s3_integer_bound_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s3_full_residual_v2.json'
PAYLOAD = BASE/'coupled_vector_320_transverse_third_s3_full_residual_v2.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = prior.gaussian(value)
    return abs(re)+abs(im)


def theta8_rows(k, label, copy, cache):
    if k == 7:
        stem = f'coupled_third_old_theta8_transport_k1_{label}_v1'
    elif k == 6 and label == '84':
        stem = f'theta8_transport_k2_84_'+('0_4' if copy < 4 else '4_8')
    else:
        raise AssertionError((k, label, copy))
    if stem not in cache:
        receipt_path = BASE/f'{stem}.json'
        receipt = json.loads(receipt_path.read_text())
        payload_path = ROOT/receipt['payload']
        assert receipt['passed'] and sha(payload_path) == receipt['payload_sha256']
        with gzip.open(payload_path, 'rt') as handle:
            payload = json.load(handle)['rows']
        cache[stem] = (receipt, payload, receipt_path, payload_path)
    receipt, payload, receipt_path, payload_path = cache[stem]
    index = receipt['copies'].index(copy)
    return [[[active, radical, value, denominator]
             for radical, active, value, denominator in row[index]]
            for row in payload], receipt_path, payload_path


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    second = json.loads(SECOND.read_text())
    third = json.loads(THIRD.read_text())
    assert second['passed'] and third['passed']
    assert json.loads(SWAP.read_text())['passed']
    assert json.loads(DEFECT_BOUND.read_text())['passed']
    with gzip.open(lower6.PAYLOAD, 'rt') as handle:
        payload6 = json.load(handle)['modules']
    receipt6 = json.loads(lower6.OUT.read_text())
    labels6 = json.loads(sextic.OUT.read_text())['source_channel_labels']
    phase = json.loads((ROOT/'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(norm(v) for rows in actions.values()
                     for row in rows for _, _, v in row)
    momentum = c@g[6]
    paction = [[(rho, complex(momentum[beta, rho]))
                for rho in range(32) if momentum[beta, rho]]
               for beta in range(32)]
    max_p = max(norm(v) for row in momentum for v in row)
    max_beta_per_rho = max(sum(bool(momentum[beta, rho]) for beta in range(32))
                           for rho in range(32))
    out = defaultdict(complex)
    cache8 = {}
    bindings = [SECOND, THIRD, SWAP, DEFECT_BOUND, lower6.PAYLOAD, Path(__file__)]
    source_records = 0
    forward_records = 0
    d1_norm_sum = 0
    d0_norm_sum = 0
    for step, (j, numerator, denominator) in enumerate(
            second['nonzero_old_fourform_theta6_terms'], 1):
        branch, degree, copy = labels6[j]
        label = branch[:2] if branch.startswith('84') else branch
        index = receipt6['modules'][label]['copy_labels'].index([degree, copy])
        exts = list(itertools.combinations(range(9), lower6.transport.LENGTHS[label]))
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        source = prior.source_column([row[index] for row in payload6[label]],
                                     exts, transformed, spinor)
        factor = 8*numerator*(165//denominator)
        d1_norm_sum += abs(factor)*max(norm(value) for value in source.values())
        source_records += len(source)
        for (ext, mask), value in source.items():
            for beta in range(32):
                for rho, pvalue in paction[beta]:
                    if mask >> rho & 1:
                        continue
                    orientation = -1 if (mask & ((1 << rho)-1)).bit_count() & 1 else 1
                    target = mask | (1 << rho)
                    for a, alpha, action in actions[ext][beta]:
                        out[(a, alpha, target)] += factor*value*pvalue*orientation*action
                        forward_records += 1
        print('D1', step, 'source', len(source), 'target_keys', len(out), flush=True)
        del source
    for step, (_, k, branch, copy, numerator, denominator) in enumerate(
            third['nonzero_old_theta8_correction_terms'], 1):
        label = branch[:2] if branch.startswith('84') else branch
        rows, receipt_path, payload_path = theta8_rows(k, label, copy, cache8)
        bindings.extend((receipt_path, payload_path))
        exts = list(itertools.combinations(range(9), lower8.LENGTHS[label]))
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        source = prior.source_column(rows, exts, transformed, spinor)
        factor = numerator*(8//denominator)
        d0_norm_sum += abs(factor)*max(norm(value) for value in source.values())
        source_records += len(source)
        for (ext, mask), value in source.items():
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                target = mask ^ bit
                for a, alpha, action in actions[ext][beta]:
                    out[(a, alpha, target)] += factor*value*orientation*action
                    forward_records += 1
        print('D0', step, 'source', len(source), 'target_keys', len(out), flush=True)
        del source
    # For a fixed theta7 target key, a D1 source mask is obtained by removing
    # at most seven labels, and a D0 source mask by adding at most 25 labels.
    # Each source mask has at most 330 external four-form components.
    bound_d1 = 7*max_beta_per_rho*330*max_p*max_action*d1_norm_sum
    bound_d0 = 25*330*max_action*d0_norm_sum
    bound = bound_d1+bound_d0
    assert bound < 2**53, bound
    mismatch = []
    nonzero = 0
    rows = []
    by_grade = Counter()
    for key, value in out.items():
        if value:
            nonzero += 1
            re, im = prior.gaussian(value)
            rows.append([*key, re, im])
            by_grade[(key[2] & 0xffff).bit_count()] += 1
            if len(mismatch) < 8:
                mismatch.append([list(key), [re, im]])
    rows.sort()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-transverse-third-s3-full-residual-payload-v2',
                                  'integer_scale': 8*165*5760,
                                  'rows': rows}, separators=(',', ':')).encode())
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-full-residual-v2',
        'passed': True,
        'common_integer_scale': 8*165*5760,
        'second_correction_terms': len(second['nonzero_old_fourform_theta6_terms']),
        'third_correction_terms': len(third['nonzero_old_theta8_correction_terms']),
        'source_records': source_records,
        'forward_records': forward_records,
        'visited_target_keys': len(out),
        'nonzero_full_residual_keys': nonzero,
        'nonzero_by_radical_grade': dict(sorted(by_grade.items())),
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'mismatch_examples': mismatch,
        'maximum_projected_action_L1': max_action,
        'maximum_momentum_L1': max_p,
        'maximum_beta_per_rho': max_beta_per_rho,
        'conservative_D1_per_key_bound': bound_d1,
        'conservative_D0_per_key_bound': bound_d0,
        'conservative_total_per_key_bound': bound,
        'ieee754_exact_integer_limit': 2**53,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in set(bindings)},
        'boundary': ('Full residual of the selected s-cubed theta8 correction, '
                     'including exact nonzero coordinates. This is an '
                     'incomplete correction, not a no-go theorem; its '
                     'off-support spill can be addressed by correction '
                     'freedom or additional theta8 channels.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'passed': report['passed'], 'nonzero': nonzero,
                      'keys': len(out), 'bound': bound, 'examples': mismatch[:2]}))


if __name__ == '__main__':
    main()
