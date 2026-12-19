#!/usr/bin/env python3
"""Selected exact mixed s-linear second-order defect and old-source rank."""

import gzip
import hashlib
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
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = replay.BASE
OUT = BASE / 'coupled_vector_320_transverse_mixed_second_screen_v1.json'
PAYLOAD = BASE / 'coupled_vector_320_transverse_mixed_second_selected_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    fixed = json.loads(replay.WITNESS.read_text())
    cross = json.loads(transverse.OUT.read_text())
    assert fixed['passed'] and cross['passed']
    denominator = math.lcm(*(term[2] for receipt in (fixed, cross)
                             for term in receipt['nonzero_correction_terms']))
    assert denominator == 5760
    fixed['common_denominator'] = denominator
    cross['common_denominator'] = denominator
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
                                if projected[a][alpha, beta]]
                               for beta in range(32)]
    result = defaultdict(complex)
    records = 0
    source_counts = []
    for witness, momentum in ((fixed, c @ g[6]), (cross, c @ g[1])):
        terms = replay.sources(witness, spinor)
        source_counts.append(sum(len(source) for _, _, source in terms))
        paction = [[(rho, complex(momentum[beta, rho]))
                    for rho in range(32) if momentum[beta, rho]]
                   for beta in range(32)]
        for j, scale, source in terms:
            actions = form_actions if j < 30 else vector_actions
            for (ext, mask), value in source.items():
                for beta in range(32):
                    for rho, pvalue in paction[beta]:
                        if mask >> rho & 1:
                            continue
                        orientation = -1 if (mask & ((1 << rho) - 1)).bit_count() & 1 else 1
                        target = mask | (1 << rho)
                        for a, alpha, action in actions[ext][beta]:
                            records += 1
                            if sextic.selected(a, alpha, target):
                                result[(a, alpha, target)] += scale * value * pvalue * orientation * action
    defect = {key: old.gaussian(value) for key, value in result.items() if value}
    with gzip.open(sextic.SELECTED_PAYLOAD, 'rt') as handle:
        data = json.load(handle)
    columns = [{(a, alpha, mask): (re, im) for a, alpha, mask, re, im in rows}
               for rows in data['columns']]
    ranks = {}
    for prime in (65521, 65537):
        old_rank = sextic.rank_with_pivots(columns, prime)[0]
        augmented = sextic.rank_with_pivots(columns + [defect], prime)[0]
        ranks[str(prime)] = {'old_rank': old_rank, 'with_mixed_defect': augmented,
                             'new_direction': augmented - old_rank}
    payload = {'schema': 'coupled-vector-320-transverse-mixed-second-selected-v1',
               'integer_scale': denominator,
               'rows': [[a, alpha, mask, re, im]
                        for (a, alpha, mask), (re, im) in sorted(defect.items())]}
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps(payload, separators=(',', ':')).encode())
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-mixed-second-screen-v1',
        'passed': True,
        'momentum_family': 'p(s)=v1+s w1',
        'mixed_defect': 'D1(w1) a1(v1)+D1(v1) a1(w1)',
        'integer_scale': denominator,
        'first_lift_source_records': source_counts,
        'raw_action_records': records,
        'selected_nonzero_target_keys': len(defect),
        'two_prime_old_fourform_theta6_rank': ranks,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (replay.WITNESS, transverse.OUT, sextic.SELECTED_PAYLOAD,
                      Path(__file__))},
        'boundary': ('Selected necessary screen only for the mixed s-linear '
                     'second momentum equation. Old four-form theta6 '
                     'corrections only; vector corrections and homogeneous '
                     'first-lift freedom are not screened. Even zero rank '
                     'growth is not a full lift.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'selected_keys': len(defect), 'ranks': ranks,
                      'records': records}))


if __name__ == '__main__':
    main()
