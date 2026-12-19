#!/usr/bin/env python3
"""Full deterministic selected grade-nine replay of the joint old correction."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
JOINT = BASE/'coupled_vector_320_t4_s4_old_grade89_joint_v1.json'
OUT = BASE/'coupled_vector_320_t4_s4_grade9_joint_fullsample_v1.json'
PAYLOAD = BASE/'coupled_vector_320_t4_s4_grade9_joint_fullsample_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    joint = json.loads(JOINT.read_text())
    assert joint['passed'] and joint['exact_selected_grade9_guard_zero']
    terms = [item for item in joint['exact_solution_terms'] if item[1] == 9]
    assert len(terms) == 2 and all(item[-1] == 1 for item in terms)
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = prior.scalar.frame()
    spinor = prior.prior.spinor_maps(g, c, phase, prior.cd.charge_dual())
    max_spin = max(prior.bound.norm(complex(*value)) for block in spinor for _, value in block)
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = prior.sextic.projected_actions(gamma, c, metric, dual_gamma)
    action_pairs = {ext: [[(a, alpha, prior.prior.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in actions.items()}
    out = defaultdict(lambda: [0, 0])
    bindings = [JOINT, phase_path, Path(__file__)]
    source_records = forward_records = selected_records = 0
    max_assembly = 0
    for _, k, branch, copy, numerator, denominator in terms:
        assert k == 9 and denominator == 1
        label = branch[:2] if branch.startswith('84') else branch
        transport_path = BASE/f'coupled_vector_320_t4_theta10_old_transport_k9_{label}_0_{3 if label == "36" else 4}_v1.json'
        transport = json.loads(transport_path.read_text())
        assert transport['passed']
        payload_path = ROOT/transport['payload']
        assert sha(payload_path) == transport['payload_sha256']
        with gzip.open(payload_path, 'rt') as handle:
            rows = json.load(handle)['rows']
        records = [row[transport['copies'].index(copy)] for row in rows]
        assembly = prior.bound.source_bound(records, branch, 10, max_spin)
        max_assembly = max(max_assembly, assembly['source_L1_accumulation_bound'])
        assert assembly['source_L1_accumulation_bound'] < 2**53
        exts = list(itertools.combinations(range(9), prior.lower.LENGTHS[label]))
        transformed = {ext: prior.prior.vector_transport(ext, branch) for ext in exts}
        source = prior.prior.source_column(records, exts, transformed, spinor)
        source_records += len(source)
        for (ext, mask), value in source.items():
            source_pair = prior.prior.gaussian(value)
            remaining = mask >> 16
            while remaining:
                low_bit = remaining & -remaining
                beta = low_bit.bit_length()-1+16
                remaining ^= low_bit
                bit = 1 << beta
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                target = mask ^ bit
                for a, alpha, action in action_pairs[ext][beta]:
                    forward_records += 1
                    if not prior.sextic.selected(a, alpha, target):
                        continue
                    selected_records += 1
                    re, im = prior.mul(source_pair, action)
                    row = out[a, alpha, target]
                    row[0] += numerator*orientation*re
                    row[1] += numerator*orientation*im
        bindings.extend((transport_path, payload_path))
        print('source', branch, copy, len(source), 'selected', len(out), flush=True)
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    assert all((mask & 0xffff).bit_count() == 9 for _, _, mask, _, _ in residual)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-grade9-joint-fullsample-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-grade9-joint-fullsample-v1',
              'passed': True, 'source_terms': len(terms),
              'source_records': source_records, 'forward_records': forward_records,
              'selected_forward_records': selected_records,
              'visited_selected_grade9_keys': len(out),
              'nonzero_selected_grade9_keys': len(residual),
              'max_source_assembly_L1_bound': max_assembly,
              'exact_integer_target_accumulation': True,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Full deterministic selected grade-nine replay of the joint correction; not full coordinate coverage or a fourth-order lift.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_selected_grade9': len(residual), 'visited': len(out)}))


if __name__ == '__main__':
    main()
