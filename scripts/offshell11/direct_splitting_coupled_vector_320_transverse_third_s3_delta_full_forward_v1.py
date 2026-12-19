#!/usr/bin/env python3
"""Full-coordinate replay of the correction delta against the recorded spill."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta4_lowering as lower
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import direct_splitting_coupled_vector_320_theta2_third_source_integer_bound_v1 as bound
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DELTA = BASE/'coupled_vector_320_transverse_third_s3_spill_exact_v1.json'
SPILL = BASE/'coupled_vector_320_transverse_third_s3_full_residual_v2.json.gz'
SWAP = BASE/'coupled_vector_320_transverse_theta8_highgrade_transport_swap_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s3_delta_full_forward_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
    rows = [[[active, radical, value, denominator]
             for radical, active, value, denominator in row[index]]
            for row in payload]
    return rows, receipt_path, payload_path


def main():
    assert not OUT.exists()
    delta = json.loads(DELTA.read_text())
    assert delta['passed'] and json.loads(SWAP.read_text())['passed']
    with gzip.open(SPILL, 'rt') as handle:
        spill = json.load(handle)
    assert len(spill['rows']) == 28560
    out = defaultdict(complex)
    scale = 60
    for a, alpha, mask, re, im in spill['rows']:
        out[(a, alpha, mask)] = complex(scale*re, scale*im)
    phase = json.loads((ROOT/'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    max_spin = max(bound.norm(complex(*coefficient))
                   for block in spinor for _, coefficient in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(bound.norm(z) for ext in actions.values() for beta in ext
                     for _, _, z in beta)
    cache = {}
    bindings = [DELTA, SPILL, SWAP, Path(__file__)]
    source_records = 0
    forward_records = 0
    max_source_sum = 0
    for step, (_, k, branch, copy, numerator, denominator) in enumerate(
            delta['nonzero_old_theta8_delta_terms'], 1):
        label = branch[:2] if branch.startswith('84') else branch
        rows, receipt_path, payload_path = theta8_rows(k, label, copy, cache)
        bindings.extend((receipt_path, payload_path))
        assembly = bound.source_bound(rows, branch, 8, max_spin)
        assert assembly['source_L1_accumulation_bound'] < 2**53
        exts = list(itertools.combinations(range(9), lower.LENGTHS[label]))
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        source = prior.source_column(rows, exts, transformed, spinor)
        assert scale % denominator == 0
        factor = numerator*(scale//denominator)
        max_source_sum += abs(factor)*max(bound.norm(value)
                                          for value in source.values())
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
        print('delta', step, 'source', len(source), 'target_keys', len(out), flush=True)
        del source
    spill_bound = scale*max(abs(re)+abs(im) for _, _, _, re, im in spill['rows'])
    target_bound = spill_bound + 25*330*max_action*max_source_sum
    assert target_bound < 2**53, target_bound
    mismatch = []
    by_grade = Counter()
    for key, value in out.items():
        if value:
            pair = prior.gaussian(value)
            by_grade[(key[2] & 0xffff).bit_count()] += 1
            if len(mismatch) < 8:
                mismatch.append([list(key), list(pair)])
    nonzero = sum(by_grade.values())
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-delta-full-forward-v1',
        'passed': nonzero == 0,
        'initial_spill_keys': len(spill['rows']),
        'delta_terms': len(delta['nonzero_old_theta8_delta_terms']),
        'source_records': source_records,
        'forward_records': forward_records,
        'visited_target_keys': len(out),
        'nonzero_full_residual_keys': nonzero,
        'nonzero_by_radical_grade': dict(sorted(by_grade.items())),
        'mismatch_examples': mismatch,
        'additional_integer_scale': scale,
        'conservative_total_per_key_bound': target_bound,
        'ieee754_exact_integer_limit': 2**53,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in set(bindings)},
        'boundary': ('Full-coordinate replay of the delta added to the '
                     'previously recorded exact residual. A pass proves the '
                     's-cubed third-order coefficient for this lower-order '
                     'choice, not the s-linear/s-squared coefficients, '
                     'source constraints or physical quotient.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'passed': report['passed'], 'nonzero': nonzero,
                      'grades': report['nonzero_by_radical_grade'],
                      'keys': len(out), 'bound': target_bound}))


if __name__ == '__main__':
    main()
