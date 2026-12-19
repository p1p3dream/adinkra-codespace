#!/usr/bin/env python3
"""Full grade-zero check and grade-one spill for the first fixed-null repair."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE/'coupled_vector_320_t4_s0_grade0_old_exact_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s0_defect_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_grade01_old_full_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')
SCALE = 7


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    defect = json.loads(DEFECT.read_text())
    assert solution['passed'] and defect['passed']
    defect_payload = ROOT/defect['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    out = defaultdict(lambda: [0, 0])
    for a, alpha, mask, re, im in defect_rows:
        if (mask & 0xffff).bit_count() <= 1:
            out[a, alpha, mask] = [-SCALE*re, -SCALE*im]
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    action_pairs = {ext: [[(a, alpha, old.gaussian(value))
                           for a, alpha, value in row] for row in rows]
                    for ext, rows in actions.items()}
    bindings = [SOLUTION, DEFECT, defect_payload, phase_path, Path(__file__)]
    source_keys = forward_records = 0
    for term in solution['solution_terms']:
        k, branch, copy = term['channel']
        label = branch[:2] if branch.startswith('84') else branch
        count = 1 if k == 0 else 3
        receipt_path = BASE/f'coupled_vector_320_t4_s0_old_transport_k{k}_{label}_0_{count}_v1.json'
        receipt = json.loads(receipt_path.read_text())
        assert receipt['passed']
        payload_path = ROOT/receipt['payload']
        assert sha(payload_path) == receipt['payload_sha256']
        with gzip.open(payload_path, 'rt') as handle:
            rows = json.load(handle)['rows']
        coefficient = SCALE*Fraction(*term['coefficient'])
        assert coefficient.denominator == 1
        records = exact_source.combine(rows, [(copy, coefficient)])
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source, _ = exact_source.exact_source_column(records, exts,
                                                     transformed, spinor)
        source_keys += len(source)
        for (ext, mask), source_pair in source.items():
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                target = mask ^ bit
                grade = (target & 0xffff).bit_count()
                if grade > 1:
                    continue
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                for a, alpha, action in action_pairs[ext][beta]:
                    forward_records += 1
                    re, im = exact_source.prior.mul(source_pair, action)
                    slot = out[a, alpha, target]
                    slot[0] += orientation*re
                    slot[1] += orientation*im
        bindings.extend((receipt_path, payload_path))
        print('term', term['channel'], 'source', len(source),
              'visited', len(out), flush=True)
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    grades = Counter((mask & 0xffff).bit_count() for _, _, mask, _, _ in residual)
    assert set(grades) <= {0, 1}
    assert grades.get(0, 0) == 0
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s0-grade01-old-full-payload-v1',
                                 'integer_scale_multiplier': SCALE,
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s0-grade01-old-full-v1',
              'passed': True, 'integer_scale_multiplier': SCALE,
              'source_terms': len(solution['solution_terms']),
              'source_keys': source_keys, 'forward_records': forward_records,
              'full_target_keys_visited': len(out),
              'nonzero_residual_by_grade': dict(sorted(grades.items())),
              'full_grade0_zero': True,
              'exact_integer_source_and_target': True,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in bindings},
              'boundary': 'The displayed two-term old correction clears full grade zero and exposes grade-one spill. Grade two, vector channels and complete fourth-order closure remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'grades': dict(sorted(grades.items()))}, sort_keys=True))


if __name__ == '__main__':
    main()
