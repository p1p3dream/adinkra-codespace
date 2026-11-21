#!/usr/bin/env python3
"""Independent off-sample grade-three spill guard for the 65-term s2 delta."""

import gzip
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s2_candidate_holdout_v1 as holdout
import direct_splitting_coupled_vector_320_t4_s1_k4_old_targeted4_image_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_joint_79_exact_v1.json'
DEFECT = BASE / 'coupled_vector_320_t4_s2_selected_defect_v1.json'
K4_SCALAR = BASE / 'coupled_vector_320_theta10_highest_k4_scalar_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    solution = json.loads(SOLUTION.read_text())
    assert solution['passed'] and solution['exact_guard_zero']
    defect = json.loads(DEFECT.read_text())
    assert defect['passed']
    coefficients = {term['label']: Fraction(*term['coefficient'])
                    for term in solution['terms']}
    common = solution['common_integer_multiplier']
    bindings = {Path(__file__), SOLUTION, K4_SCALAR,
                Path(holdout.__file__), Path(filtered.__file__),
                Path(jet.__file__), Path(sextic.__file__)}
    all_keys, _, counts = holdout.holdout_keys(defect, bindings)
    keys = {key for key in all_keys if (key[2] & 0xffff).bit_count() == 3}
    assert len(keys) == counts['3'] == 96
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not (mask >> beta) & 1}
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    bindings.add(phase_path)
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    old_actions = {ext: [[(a, alpha, old.gaussian(value))
                          for a, alpha, value in row] for row in rows]
                   for ext, rows in projected.items()}
    vector_actions = {}
    for leg in (0, 1):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[leg] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        vector_actions[leg] = [[(a, alpha, old.gaussian(complex(projected[a][alpha, beta])))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]] for beta in range(32)]
    out = defaultdict(lambda: [0, 0])
    groups = []
    for start, stop in ((0, 3), (3, 8), (8, 12), (12, 16), (16, 20),
                        (20, 24), (24, 28), (28, 32)):
        stat = holdout.old_group(4, '84p', start, stop, coefficients, common,
                                 spinor, old_actions, allowed, keys, masks, out, bindings)
        groups.append(stat)
    highest = json.loads(K4_SCALAR.read_text())
    assert highest['passed'] and highest['multiplicity'] == 2
    for copy, seed in enumerate(highest['basis']):
        for leg in (0, 1):
            label = f'vector_k4_scalar_copy{copy}_leg{leg}'
            weight = common * coefficients[label]
            assert weight.denominator == 1
            records = [[[radical, active, coefficient * int(weight), 1]
                        for radical, active, coefficient in seed]]
            source, bound, included = filtered.filtered_exact_source(
                records, [()], {(): {leg: 1}}, spinor, allowed)
            forward = holdout.image(out, source, vector_actions, keys, masks)
            groups.append({'k': 4, 'branch': 'vector_scalar', 'copy': copy,
                           'leg': leg, 'source_keys': len(source),
                           'source_assembly_L1_bound': bound,
                           'included_records': included, 'forward_records': forward})
            print('VECTOR', copy, leg, len(source), forward, flush=True)
    residual = [[*key, *out[key]] for key in sorted(keys) if any(out[key])]
    report = {
        'schema': 'coupled-vector-320-t4-s2-joint79-grade3-holdout-v1',
        'passed': True, 'grade3_holdout_zero': not residual,
        'tested_keys': len(keys), 'nonzero_keys': len(residual),
        'first_nonzero': residual[:8], 'groups': groups,
        'source_multiplier_relative_to_delta': common,
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Direct exact source assembly for the 65-term delta on 96 original off-sample grade-three keys. Old/vector k5 source radical degree five cannot reach grade three. The base sampled fit was already zero there. No global s2 claim.',
    }
    path = BASE / 'coupled_vector_320_t4_s2_joint79_grade3_holdout_v1.json'
    assert not path.exists()
    path.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(path.relative_to(ROOT)), 'sha256': sha(path),
                      'grade3_holdout_zero': not residual,
                      'nonzero': len(residual)}))


if __name__ == '__main__':
    main()
