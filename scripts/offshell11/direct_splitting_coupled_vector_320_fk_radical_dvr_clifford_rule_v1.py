#!/usr/bin/env python3
"""Direct canonical-Gram audit of the near-null radical PBW rule."""

import hashlib
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'scripts/offshell11'))
import direct_splitting_coupled_vector_320_gamma_trace_identity_v1 as operator
import p06_grade24_h3_type768_highest_gate as spinor

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
FRAME = BASE / 'coupled_vector_320_fk_radical_charge_split_v1.json'
GRAM = BASE / 'coupled_vector_320_fk_dvr_gram_split_v1.json'
OUT = BASE / 'coupled_vector_320_fk_radical_dvr_clifford_rule_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def action(beta, mask, s, phase, contraction_coefficient=1):
    out = defaultdict(int)
    new = 15 - beta
    wedge_bit = 1 << new
    if not mask & wedge_bit:
        sign = -1 if (mask & (wedge_bit - 1)).bit_count() & 1 else 1
        out[mask | wedge_bit] -= phase[beta] * sign
    contraction_bit = 1 << beta
    if mask & contraction_bit:
        sign = -1 if (mask & (contraction_bit - 1)).bit_count() & 1 else 1
        out[mask ^ contraction_bit] += s * contraction_coefficient * sign
    return {k: v for k, v in out.items() if v}


def anticommutator(a, b, mask, s, phase, coefficient=1):
    out = defaultdict(int)
    for first, second in ((a, b), (b, a)):
        for middle, x in action(second, mask, s, phase, coefficient).items():
            for target, y in action(first, middle, s, phase, coefficient).items():
                out[target] += x * y
    return {k: v for k, v in out.items() if v}


def main():
    assert json.loads(FRAME.read_text())['passed']
    assert json.loads(GRAM.read_text())['passed']
    phase, _ = spinor.phase_adapter(spinor.read_gamma())
    invariant = np.fliplr(np.diag(phase))
    g, c, _, _, _ = operator.frame()
    h0, h1 = -c @ g[1], -c @ g[6]
    assert not np.any(h0[:16, :16])
    assert np.array_equal(h1[:16, :16], -invariant)
    probes = (0, 1, 1 << 15, 0x00ff, 0x5555, 0xffff)
    checks = 0
    for s in (0, 1, -1, 2):
        for mask in probes:
            for a in range(16):
                for b in range(16):
                    wanted = {mask: int(2 * s * h1[a, b])} if h1[a, b] and s else {}
                    assert anticommutator(a, b, mask, s, phase) == wanted
                    checks += 1
    assert anticommutator(0, 15, 0, 1, phase, -2) != {0: int(2 * h1[0, 15])}
    report = {
        'schema': 'coupled-vector-320-fk-radical-dvr-clifford-rule-v1',
        'passed': True,
        'canonical_radical_half_gram_s_derivative': 'H1[0:16,0:16]=-B, B[a,b]=phase[a]*delta(b,15-a)',
        'null_wedge_rule': 'D_beta inserts formal label 15-beta with coefficient -phase[beta] and left exterior orientation',
        'first_s_contraction_rule': 'D_beta removes formal label beta with coefficient +1 and left interior orientation',
        'full_radical_anticommutator': '{D_a,D_b}=-2*s*B[a,b]',
        'sampled_identity_checks': checks,
        'wrong_contraction_coefficient_detected': True,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (FRAME, GRAM, Path(operator.__file__),
                          Path(spinor.__file__), Path(__file__))},
        'boundary': 'Exact near-null radical Clifford rule in the fixed formal PBW frame. This does not by itself certify the external 320 projection, the first-order source obstruction, or a physical readout.'
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'checks': checks}))


if __name__ == '__main__':
    main()
