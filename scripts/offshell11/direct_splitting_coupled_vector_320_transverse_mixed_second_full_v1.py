#!/usr/bin/env python3
"""Full exact-integer replay of the mixed transverse second-order equation."""

import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta2_first_lift_independent_v1 as replay
import direct_splitting_coupled_vector_320_theta2_transverse_first_lift_v1 as transverse
import direct_splitting_coupled_vector_320_transverse_mixed_second_exact_v1 as exact
import direct_splitting_coupled_vector_320_transverse_mixed_second_offsample_v1 as audit
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = replay.BASE
OUT = BASE / 'coupled_vector_320_transverse_mixed_second_full_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(out, key, value):
    if value == (0, 0):
        return
    prior = out.get(key, (0, 0))
    new = prior[0] + value[0], prior[1] + value[1]
    if new == (0, 0):
        out.pop(key, None)
    else:
        out[key] = new


def main():
    assert not OUT.exists()
    fixed = json.loads(replay.WITNESS.read_text())
    cross = json.loads(transverse.OUT.read_text())
    correction = json.loads(exact.OUT.read_text())
    offsample = json.loads(audit.OUT.read_text())
    assert all(x['passed'] for x in (fixed, cross, correction, offsample))
    first_den = math.lcm(*(x[2] for z in (fixed, cross)
                           for x in z['nonzero_correction_terms']))
    second_den = math.lcm(*(x[2] for x in correction['nonzero_old_fourform_theta6_terms']))
    fixed['common_denominator'] = cross['common_denominator'] = first_den
    assert first_den == 5760
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    form_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    vector_actions = {}
    for ext in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        vector_actions[ext] = [[(a, alpha, complex(projected[a][alpha, beta]))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]] for beta in range(32)]
    out = {}
    d1_records = 0
    first_source_counts = []
    for witness, momentum in ((fixed, c @ g[6]), (cross, c @ g[1])):
        terms = replay.sources(witness, spinor)
        first_source_counts.append(sum(len(source) for _, _, source in terms))
        paction = [[(rho, audit.pair(momentum[beta, rho]))
                    for rho in range(32) if momentum[beta, rho]]
                   for beta in range(32)]
        for j, scale, source in terms:
            actions = form_actions if j < 30 else vector_actions
            factor = scale * second_den
            for (ext, mask), value in source.items():
                source_value = audit.pair(value)
                for beta in range(32):
                    for rho, pvalue in paction[beta]:
                        if mask >> rho & 1:
                            continue
                        orientation = -1 if (mask & ((1 << rho) - 1)).bit_count() & 1 else 1
                        target = mask | (1 << rho)
                        for a, alpha, action in actions[ext][beta]:
                            z = audit.mul(audit.mul(source_value, pvalue), audit.pair(action))
                            add(out, (a, alpha, target),
                                (factor * orientation * z[0], factor * orientation * z[1]))
                            d1_records += 1
        print('D1 branch done', len(out), flush=True)
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    lower_receipt = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    d0_records = 0
    second_source_records = 0
    for step, (j, numerator, denominator) in enumerate(
            correction['nonzero_old_fourform_theta6_terms'], 1):
        branch, degree, copy = labels[j]
        label = branch[:2] if branch.startswith('84') else branch
        index = lower_receipt['modules'][label]['copy_labels'].index([degree, copy])
        exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source = old.source_column([row[index] for row in payload[label]],
                                   exts, transformed, spinor)
        factor = numerator * (second_den // denominator)
        second_source_records += len(source)
        for (ext, mask), value in source.items():
            source_value = audit.pair(value)
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length() - 1
                remaining ^= bit
                orientation = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
                target = mask ^ bit
                for a, alpha, action in form_actions[ext][beta]:
                    z = audit.mul(source_value, audit.pair(action))
                    add(out, (a, alpha, target),
                        (factor * orientation * z[0], factor * orientation * z[1]))
                    d0_records += 1
        print('D0 term', step, 'residual_keys', len(out), flush=True)
        del source
    examples = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in list(out.items())[:8]]
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-mixed-second-full-v1',
        'passed': not out,
        'common_integer_scale': first_den * second_den,
        'first_source_records': first_source_counts,
        'second_source_records': second_source_records,
        'd1_action_records': d1_records,
        'd0_action_records': d0_records,
        'nonzero_full_residual_keys': len(out),
        'mismatch_examples': examples,
        'arithmetic': 'Python arbitrary-precision integer pairs for all accumulators',
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (replay.WITNESS, transverse.OUT, exact.OUT, audit.OUT,
                      lowering.PAYLOAD, sextic.OUT, Path(__file__))},
        'boundary': ('Full mixed s-linear second-order projected equation '
                     'for one chosen first-lift representative. The pure '
                     's-squared equation, higher momentum orders, C_sigma, '
                     'intrinsic Fhat and gauge quotient remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'passed': report['passed'], 'nonzero': len(out),
                      'examples': examples[:2]}))


if __name__ == '__main__':
    main()
