#!/usr/bin/env python3
"""Leading scalar overlap of the unique 84p/N3 Γ4D-kernel combination."""
import gzip
import hashlib
import json
import struct
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_84p_n3_action as prior
import direct_splitting_fourform330_high_probe as high
import vector_grade14_strict_incoming_radical as old
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import p06_grade24_h3_type768_physical_source as adapter

OUT = ROOT / 'results/direct_splitting_fourform330_d1_20261031/84p_n3_scalar.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    action_receipt = json.loads(prior.OUT.read_text())
    if not action_receipt['passed'] or action_receipt['constraint_residual_primitive_kernel'] != [-61, 357, 40, 210]:
        raise AssertionError('84p kernel input drift')
    with gzip.open(prior.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)
    phases = json.loads(prior.PHASE.read_text())['abstract_spinor_phase_from_physical']
    t = cd.charge_dual()
    rflat = np.array(struct.unpack_from('<2048q', adapter.JOIN.read_bytes(), 8 + 168),
                     dtype=np.int64).reshape(32, 32, 2)
    spinor_inverse = rflat[:, :, 0] + 1j * rflat[:, :, 1]
    sources = prior.source_join(payload['intertwiners'], phases, spinor_inverse, t)
    kernel = action_receipt['constraint_residual_primitive_kernel']
    source = defaultdict(complex)
    for coefficient, channel in zip(kernel, sources):
        for key, value in channel.items():
            source[key] += coefficient * value
    source = {key: value for key, value in source.items() if value}
    operators, _, _ = high.operators(t)
    rows, inverse = cd.read_join()
    symbol = defaultdict(complex)
    cache = {}
    for (external, physical, radial), source_value in source.items():
        for (a, b), (coefficient, metric) in operators[prior.TRIPLES[external]].items():
            key = physical, a, b
            if key not in cache:
                steps = []
                for state, value in inverse[physical].items():
                    first, middle = cd.g_act(b, state)
                    second, output = cd.g_act(a, middle)
                    if first * second:
                        steps.append((output, first * second * complex(*value)))
                    if metric:
                        steps.append((state, -metric * complex(*value)))
                cache[key] = steps
            mask = sum(1 << r for r in radial)
            for active, value in cache[key]:
                symbol[(active, mask)] += source_value * complex(*coefficient) * value
    symbol = {key: prior.gaussian(value) for key, value in symbol.items() if value}
    coordinates = [old.physical_coordinate(symbol, target, rows, inverse)
                   for target in old.TARGETS]
    reference = [old.b_coordinate(target) for target in old.TARGETS]
    if reference != [48, -48, -48, 48]:
        raise AssertionError('scalar reference drift')
    ratios = []
    for value, b in zip(coordinates, reference):
        if value[0] % b or value[1] % b:
            raise AssertionError('nonintegral b ratio')
        ratios.append((value[0] // b, value[1] // b))
    report = {
        'schema': 'direct-splitting-fourform330-d1-84p-n3-scalar-v1',
        'passed': True, 'kernel': kernel,
        'kernel_source_support': len(source), 'output_N3_symbol_support': len(symbol),
        'four_physical_scalar_coordinates': [list(x) for x in coordinates],
        'reference_b_coordinates': reference,
        'ratios_to_b': [list(x) for x in ratios],
        'ratio_consistent': len(set(ratios)) == 1,
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (prior.OUT, prior.PAYLOAD, prior.PHASE, cd.GAMMA,
                                  cd.SCREEN, cd.JOIN, cd.QN, cd.IMAGE)},
        'boundary': 'Leading null-symbol scalar overlap only. The source is Γ4D-closed at s0 but higher-s lift and actual C_sigma membership have not been proved. A nonzero coordinate is not yet an intrinsic constrained scalar unit or physical head.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'source_support': len(source), 'output_support': len(symbol),
                      'ratios': report['ratios_to_b']}))


if __name__ == '__main__':
    main()
