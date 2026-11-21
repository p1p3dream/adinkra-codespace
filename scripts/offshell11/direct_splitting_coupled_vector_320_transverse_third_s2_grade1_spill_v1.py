#!/usr/bin/env python3
"""Save the exact grade-one spill created by the s2 grade-two repair."""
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
import direct_splitting_coupled_vector_320_transverse_third_s2_grade12_delta_full_v1 as prior
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DELTA = BASE/'coupled_vector_320_transverse_third_s2_grade23_joint_delta_v1.json'
CONTROL = BASE/'coupled_vector_320_transverse_third_s2_grade12_delta_full_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade1_spill_v1.json'
PAYLOAD = BASE/'coupled_vector_320_transverse_third_s2_grade1_spill_v1.json.gz'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    delta = json.loads(DELTA.read_text())
    control = json.loads(CONTROL.read_text())
    assert delta['passed'] and delta['exact_sample_passed']
    assert control['nonzero_full_residual_keys_by_grade'] == {'1': 33184, '2': 0}
    terms = [term for term in delta['exact_terms'] if term[0] == 2]
    assert len(terms) == 8
    scale = math.lcm(*(term[-1] for term in delta['exact_terms']))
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
    bindings = {DELTA, CONTROL, phase_path, Path(__file__), Path(prior.__file__)}
    source_records = 0
    for step, (k, branch, copy, numerator, denominator) in enumerate(terms, 1):
        assert k == 2 and scale % denominator == 0
        rows = prior.transport_rows(k, branch, copy, cache, bindings)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS['84']))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source = filtered.filtered_source(rows, exts, transformed, spinor,
                                          full.GradeAllow((2,)))
        factor = numerator*(scale//denominator)
        for key, value in source.items():
            full.add_source(combined, key, value, factor)
        source_records += len(source)
        print('delta', step, 'source', len(source), 'combined', len(combined), flush=True)
    residual = {}
    action_records = 0
    for (ext, mask), value in combined.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask^bit
            if (target&65535).bit_count() != 1:
                continue
            orientation = -1 if (mask&(bit-1)).bit_count()&1 else 1
            for a, alpha, action in actions[ext][beta]:
                z = probe.mul(value, action)
                full.add_target(residual, (a, alpha, target),
                                (orientation*z[0], orientation*z[1]))
                action_records += 1
    assert len(residual) == 33184, len(residual)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as compressed:
            compressed.write(b'{"schema":"coupled-vector-320-s2-grade1-spill-payload-v1","rows":[')
            for j, ((a, alpha, mask), (re, im)) in enumerate(sorted(residual.items())):
                if j:
                    compressed.write(b',')
                compressed.write(json.dumps([a, alpha, mask, re, im],
                                            separators=(',', ':')).encode())
            compressed.write(b']}')
    report = {'schema': 'coupled-vector-320-s2-grade1-spill-v1',
              'passed': True, 'integer_scale': scale,
              'delta_terms_used': len(terms), 'source_records': source_records,
              'combined_source_support': len(combined),
              'forward_action_records': action_records,
              'nonzero_full_grade1_spill_keys': len(residual),
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in sorted(bindings)},
              'boundary': 'Complete exact grade-one spill of the s2 lower repair. An additional correction and its effects on grade two remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'spill': len(residual),
                      'payload_bytes': PAYLOAD.stat().st_size}), flush=True)

if __name__ == '__main__':
    main()
