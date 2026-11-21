#!/usr/bin/env python3
"""Full integer replay of the second s2 repair on grades one and two."""
import gzip
import hashlib
import itertools
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_transverse_third_full_grade_v1 as full
import direct_splitting_coupled_vector_320_transverse_third_offsample_probe_v1 as probe
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DELTA = BASE/'coupled_vector_320_transverse_third_s2_grade123_joint_old_screen_v1.json'
SPILL = BASE/'coupled_vector_320_transverse_third_s2_grade1_spill_v1.json.gz'
SPILL_RECEIPT = BASE/'coupled_vector_320_transverse_third_s2_grade1_spill_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade12_second_delta_full_v1.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def transport_rows(k, branch, copy, cache, bindings):
    label = branch[:2] if branch.startswith('84') else branch
    choices = [path for path in BASE.glob(f'theta8_transport_k{k}_{label}_*.json')
               if copy in json.loads(path.read_text())['copies']]
    assert len(choices) == 1, (k, branch, copy, choices)
    path = choices[0]
    receipt = json.loads(path.read_text())
    binary = ROOT/receipt['payload']
    if binary not in cache:
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            cache[binary] = json.load(handle)['rows']
    index = receipt['copies'].index(copy)
    bindings.update((path, binary))
    return [row[index] for row in cache[binary]]

def main():
    assert not OUT.exists()
    delta = json.loads(DELTA.read_text())
    assert delta['passed'] and delta['exact_sample_passed']
    spill_receipt = json.loads(SPILL_RECEIPT.read_text())
    assert sha(SPILL) == spill_receipt['payload_sha256']
    with gzip.open(SPILL, 'rt') as handle:
        spill = json.load(handle)
    assert len(spill['rows']) == 33184
    terms = delta['exact_terms']
    scale = math.lcm(*(term[-1] for term in terms))
    residual = {1: {(a, alpha, mask): (scale*re, scale*im)
                    for a, alpha, mask, re, im in spill['rows']}, 2: {}}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                     for a, alpha, value in row] for row in beta]
               for ext, beta in actions.items()}
    combined = {}
    cache = {}
    bindings = {DELTA, SPILL, SPILL_RECEIPT, phase_path,
                Path(__file__), Path(full.__file__)}
    source_records = 0
    for step, (k, branch, copy, numerator, denominator) in enumerate(terms, 1):
        assert k in (2, 3) and scale % denominator == 0
        label = branch[:2] if branch.startswith('84') else branch
        rows = transport_rows(k, branch, copy, cache, bindings)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source = filtered.filtered_source(rows, exts, transformed, spinor,
                                          full.GradeAllow((2, 3)))
        factor = numerator*(scale//denominator)
        for key, value in source.items():
            full.add_source(combined, key, value, factor)
        source_records += len(source)
        print('delta', step, 'source', len(source),
              'combined', len(combined), flush=True)
    action_records = {1: 0, 2: 0}
    for (ext, mask), value in combined.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask^bit
            grade = (target&65535).bit_count()
            if grade not in (1, 2):
                continue
            orientation = -1 if (mask&(bit-1)).bit_count()&1 else 1
            for a, alpha, action in actions[ext][beta]:
                z = probe.mul(value, action)
                full.add_target(residual[grade], (a, alpha, target),
                                (orientation*z[0], orientation*z[1]))
                action_records[grade] += 1
    report = {'schema': 'coupled-vector-320-s2-grade12-second-delta-full-v1',
              'passed': not any(residual.values()),
              'initial_grade1_spill_keys': len(spill['rows']),
              'delta_terms': len(terms), 'integer_scale_added_to_spill': scale,
              'combined_source_support': len(combined),
              'source_records': source_records,
              'forward_action_records_by_grade': action_records,
              'nonzero_full_residual_keys_by_grade': {str(k): len(v) for k, v in residual.items()},
              'mismatch_examples_by_grade': {str(k): [[a, alpha, mask, re, im]
                                                for (a, alpha, mask), (re, im)
                                                in sorted(v.items())[:8]]
                                            for k, v in residual.items()},
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in sorted(bindings)},
              'boundary': 'Full grade-one/two replay of the second delta relative to the first delta result. Grade-zero and original grade-three/higher equations, source constraints and physical quotient remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'passed': report['passed'],
                      'nonzero': report['nonzero_full_residual_keys_by_grade'],
                      'action_records': action_records}), flush=True)

if __name__ == '__main__':
    main()
