#!/usr/bin/env python3
"""Selected physical scalar coordinates of the p-null part of a mixed k3 head."""

import collections
import gzip
import hashlib
import json
import struct
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_84p_n3_action as prior
import direct_splitting_fourform330_high_probe as high
import vector_grade14_strict_incoming_radical as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd
import p06_grade24_h3_type768_physical_source as adapter

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
BRIDGE = BASE / 'hook429_k3_old84_intertwiner_bridge_v1.json'
INTERTWINERS = prior.PAYLOAD
PHASE = prior.PHASE
OUT = BASE / 'hook429_k3_pnull_raw_scalar_probe_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_combo(columns, coefficients):
    result = collections.defaultdict(complex)
    for coefficient, column in zip(coefficients, columns):
        if coefficient:
            for key, value in column.items():
                result[key] += coefficient * value
    return {key: value for key, value in result.items() if value}


def act(source, operators, inverse):
    symbol = collections.defaultdict(complex)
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
                symbol[(active, mask)] += (
                    source_value * complex(*coefficient) * value)
    return {key: prior.gaussian(value) for key, value in symbol.items() if value}


def main():
    bridge = json.loads(BRIDGE.read_text())
    assert bridge['passed'] and bridge['abstract_coefficient_keys_checked'] == 55296
    head = bridge['head_maps'][1]
    assert head['p_intertwiner_coefficients'] == [
        [2, 1, 0, 1], [0, 1, 0, 1], [-2, 1, 0, 1], [0, 1, 0, 1]]
    archive = json.loads(gzip.decompress(INTERTWINERS.read_bytes()))
    assert len(archive['intertwiners']) == 84
    phases = json.loads(PHASE.read_text())['abstract_spinor_phase_from_physical']
    transport = cd.charge_dual()
    raw = np.array(struct.unpack_from('<2048q', adapter.JOIN.read_bytes(), 176),
                   dtype=np.int64).reshape(32, 32, 2)
    spinor_inverse = raw[:, :, 0] + 1j * raw[:, :, 1]
    sources = prior.source_join(archive['intertwiners'], phases,
                                spinor_inverse, transport)
    operators, _, _ = high.operators(transport)
    rows, inverse = cd.read_join()
    selected_source = source_combo(sources, [2, 0, -2, 0])
    output = act(selected_source, operators, inverse)
    coordinates = [scalar.physical_coordinate(output, target, rows, inverse)
                   for target in scalar.TARGETS]
    reference = [scalar.b_coordinate(target) for target in scalar.TARGETS]
    assert reference == [48, -48, -48, 48]
    kernel_source = source_combo(sources, [-61, 357, 40, 210])
    kernel_output = act(kernel_source, operators, inverse)
    assert not kernel_output
    assert any(any(pair) for pair in coordinates)
    report = {
        'schema': 'hook429_k3_pnull_raw_scalar_probe_v1',
        'passed': True,
        'pnull_intertwiner_coefficients': [2, 0, -2, 0],
        'pnull_source_support': len(selected_source),
        'pnull_l330_symbol_support': len(output),
        'four_selected_physical_scalar_coordinates': [list(pair)
                                                       for pair in coordinates],
        'archived_scalar_reference_coordinates': reference,
        'archived_constraint_kernel_output_zero_replayed': True,
        'proof': 'The exact 84-null intertwiner bridge identifies the p-null part of the displayed mixed k3 head as 2 I0 - 2 I2. The archived physical spinor, charge-dual and external-three-form adapters transport that source to the fixed null frame. The exact p-null C Gamma4 two-D operator is applied to all transported source records, and four independent selected physical scalar coordinates are read. The archived four-intertwiner constraint-kernel combination is replayed as a zero-output convention control.',
        'boundary': 'This is the p-null contribution to raw L330 on four selected physical coordinates. The n-null contribution, full scalar14 basis adapter, Fhat action, regular source membership and gauge quotient are not computed. Nonzero selected raw coordinates would not by themselves prove a nonzero intrinsic scalar image or irreducibility.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (BRIDGE, INTERTWINERS, PHASE, adapter.JOIN,
                          cd.GAMMA, cd.SCREEN, cd.JOIN, cd.QN, cd.IMAGE,
                          Path(prior.__file__), Path(high.__file__),
                          Path(scalar.__file__), Path(cd.__file__),
                          Path(adapter.__file__), Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'coordinates': report['four_selected_physical_scalar_coordinates'],
                      'source_support': len(selected_source),
                      'output_support': len(output)}))


if __name__ == '__main__':
    main()
