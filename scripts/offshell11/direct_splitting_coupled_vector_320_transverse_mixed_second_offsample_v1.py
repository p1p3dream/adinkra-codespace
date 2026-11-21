#!/usr/bin/env python3
"""Independent exact off-sample rows for the mixed second-order correction."""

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
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = replay.BASE
OUT = BASE / 'coupled_vector_320_transverse_mixed_second_offsample_v1.json'
FIXED_DEFECT = BASE / 'coupled_vector_320_theta2_second_defect_sparse_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pair(value):
    return old.gaussian(value)


def mul(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def residue(a, alpha, mask):
    m = (1 << 64) - 1
    x = (mask * 0x9e3779b97f4a7c15 + (a * 32 + alpha + 1) * 0xbf58476d1ce4e5b9) & m
    x ^= x >> 30
    x = x * 0xbf58476d1ce4e5b9 & m
    x ^= x >> 27
    x = x * 0x94d049bb133111eb & m
    x ^= x >> 31
    return x % 32


def aggregate(terms):
    result = defaultdict(dict)
    for ext_terms in terms:
        for ext, mask, value in ext_terms:
            old_value = result[mask].get(ext, (0, 0))
            result[mask][ext] = plus(old_value, value)
    return {mask: {ext: value for ext, value in row.items() if value != (0, 0)}
            for mask, row in result.items()}


def main():
    assert not OUT.exists()
    fixed = json.loads(replay.WITNESS.read_text())
    cross = json.loads(transverse.OUT.read_text())
    correction = json.loads(exact.OUT.read_text())
    assert fixed['passed'] and cross['passed'] and correction['passed']
    first_den = math.lcm(*(x[2] for z in (fixed, cross) for x in z['nonzero_correction_terms']))
    second_den = math.lcm(*(x[2] for x in correction['nonzero_old_fourform_theta6_terms']))
    assert first_den == 5760
    fixed['common_denominator'] = cross['common_denominator'] = first_den
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    vector_actions = {}
    for ext in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        vector_actions[ext] = [[(a, alpha, complex(projected[a][alpha, beta]))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]] for beta in range(32)]
    lookup = {}
    for ext, rows in actions.items():
        lookup[ext] = [{(a, alpha): pair(value) for a, alpha, value in row}
                       for row in rows]
    for ext, rows in vector_actions.items():
        lookup[ext] = [{(a, alpha): pair(value) for a, alpha, value in row}
                       for row in rows]
    first_sources = []
    for witness in (fixed, cross):
        terms = replay.sources(witness, spinor)
        first_sources.append(aggregate(
            [[(ext, mask, (scale * z[0], scale * z[1]))
              for (ext, mask), value in source.items()
              for z in [pair(value)]] for _, scale, source in terms]))
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    lower_receipt = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    correction_terms = []
    for j, numerator, denominator in correction['nonzero_old_fourform_theta6_terms']:
        branch, degree, copy = labels[j]
        label = branch[:2] if branch.startswith('84') else branch
        index = lower_receipt['modules'][label]['copy_labels'].index([degree, copy])
        exts = list(itertools.combinations(range(9), lowering.transport.LENGTHS[label]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source = old.source_column([row[index] for row in payload[label]],
                                   exts, transformed, spinor)
        scale = numerator * (second_den // denominator)
        correction_terms.append([(ext, mask, (scale * z[0], scale * z[1]))
                                 for (ext, mask), value in source.items()
                                 for z in [pair(value)]])
    second_source = aggregate(correction_terms)
    with gzip.open(FIXED_DEFECT, 'rt') as handle:
        rows = json.load(handle)['rows']
    candidates = [(a, alpha, mask) for a, alpha, mask, re, im in rows
                  if residue(a, alpha, mask) == 1]
    assert len(candidates) >= 512
    targets = [candidates[i * len(candidates) // 512] for i in range(512)]
    momenta = (c @ g[6], c @ g[1])
    pactions = [{rho: [(beta, pair(momentum[beta, rho])) for beta in range(32)
                        if momentum[beta, rho]] for rho in range(32)}
                for momentum in momenta]
    mismatch = []
    nonzero_defect = 0
    for a, alpha, mask in targets:
        defect = (0, 0)
        for source_map, paction in zip(first_sources, pactions):
            bits = mask
            while bits:
                bit = bits & -bits
                rho = bit.bit_length() - 1
                bits ^= bit
                source_mask = mask ^ bit
                sign = -1 if (source_mask & (bit - 1)).bit_count() & 1 else 1
                for ext, value in source_map.get(source_mask, {}).items():
                    for beta, pvalue in paction[rho]:
                        action = lookup[ext][beta].get((a, alpha))
                        if action:
                            term = mul(mul(value, pvalue), action)
                            defect = plus(defect, (sign * term[0], sign * term[1]))
        nonzero_defect += defect != (0, 0)
        image = (0, 0)
        for beta in range(32):
            bit = 1 << beta
            if mask & bit:
                continue
            source_mask = mask | bit
            sign = -1 if (source_mask & (bit - 1)).bit_count() & 1 else 1
            for ext, value in second_source.get(source_mask, {}).items():
                action = lookup[ext][beta].get((a, alpha))
                if action:
                    term = mul(value, action)
                    image = plus(image, (sign * term[0], sign * term[1]))
        residual = plus((second_den * defect[0], second_den * defect[1]), image)
        if residual != (0, 0) and len(mismatch) < 8:
            mismatch.append([a, alpha, mask, *residual])
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-mixed-second-offsample-v1',
        'passed': not mismatch,
        'offsample_rule': 'hash residue 1 modulo 32, 512 evenly spaced keys from fixed-defect support',
        'first_integer_scale': first_den,
        'relative_correction_scale': second_den,
        'candidate_offsample_keys': len(candidates),
        'target_keys_checked': len(targets),
        'nonzero_mixed_defect_keys': nonzero_defect,
        'mismatch_examples': mismatch,
        'first_source_masks': [len(x) for x in first_sources],
        'second_source_masks': len(second_source),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (replay.WITNESS, transverse.OUT, exact.OUT, FIXED_DEFECT,
                      lowering.PAYLOAD, Path(__file__))},
        'boundary': ('Disjoint deterministic exact-integer row audit only. '
                     'It does not prove the full mixed second-order equation '
                     'or any C_sigma/Fhat physical claim.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'passed': report['passed'], 'nonzero_defect': nonzero_defect,
                      'mismatches': mismatch[:2]}))


if __name__ == '__main__':
    main()
