#!/usr/bin/env python3
"""Full-coordinate grade-nine replay of the selected mixed fourth-order repair."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE / 'coupled_vector_320_t4_s4_k9_joint_exact_v1.json'
VECTOR = BASE / 'coupled_vector_320_theta10_vector_descent_k9_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s4_k9_joint_grade9_full_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(left, right):
    return (left[0]*right[0]-left[1]*right[1],
            left[0]*right[1]+left[1]*right[0])


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    solution = json.loads(SOLUTION.read_text())
    vector_receipt = json.loads(VECTOR.read_text())
    assert solution['passed'] and vector_receipt['passed']
    terms = [x for x in solution['solution_terms'] if x['channel'][1] == 9]
    assert len(terms) == 6 and all(x['coefficient'][1] == 1 for x in terms)
    vector_payload = ROOT / vector_receipt['payload']
    assert sha(vector_payload) == vector_receipt['payload_sha256']
    with gzip.open(vector_payload, 'rt') as handle:
        vector_rows = json.load(handle)['rows']
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    vector_actions = {}
    for axis in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[axis] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        vector_actions[axis] = [[(a, alpha, complex(projected[a][alpha, beta]))
                                 for a in range(11) for alpha in range(32)
                                 if projected[a][alpha, beta]] for beta in range(32)]
    out = defaultdict(lambda: [0, 0])
    bindings = [SOLUTION, VECTOR, vector_payload, phase_path, Path(__file__)]
    source_records = forward_records = 0
    for term in terms:
        channel = term['channel']
        coefficient = term['coefficient'][0]
        if channel[0] == 'old':
            _, _, branch, copy = channel
            label = branch[:2] if branch.startswith('84') else branch
            count = 3 if label == '36' else 4
            transport_path = BASE / f'coupled_vector_320_t4_theta10_old_transport_k9_{label}_0_{count}_v1.json'
            transport = json.loads(transport_path.read_text())
            assert transport['passed']
            payload_path = ROOT / transport['payload']
            assert sha(payload_path) == transport['payload_sha256']
            with gzip.open(payload_path, 'rt') as handle:
                rows = json.load(handle)['rows']
            records = [row[transport['copies'].index(copy)] for row in rows]
            exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            source = old.source_column(records, exts, transformed, spinor)
            actions = old_actions
            bindings.extend((transport_path, payload_path))
        else:
            assert channel == ['vector9', 9, 0]
            records = [row[0] for row in vector_rows]
            exts = [(i,) for i in range(9)]
            transformed = {ext: {2+axis: value
                                 for axis, value in adapter.vector_numerators(ext[0])}
                           for ext in exts}
            source = old.source_column(records, exts, transformed, spinor)
            actions = vector_actions
        source_records += len(source)
        for (ext, mask), value in source.items():
            source_pair = old.gaussian(value)
            active = mask >> 16
            while active:
                bit = active & -active
                beta = bit.bit_length()-1+16
                active ^= bit
                target = mask ^ (1 << beta)
                orientation = -1 if (mask & ((1 << beta)-1)).bit_count() & 1 else 1
                for a, alpha, action in actions[ext][beta]:
                    forward_records += 1
                    re, im = mul(source_pair, old.gaussian(action))
                    slot = out[a, alpha, target]
                    slot[0] += coefficient*orientation*re
                    slot[1] += coefficient*orientation*im
        print('term', channel, 'source', len(source), 'visited', len(out), flush=True)
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    assert all((mask & 0xffff).bit_count() == 9 for _, _, mask, _, _ in residual)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s4-k9-joint-grade9-full-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s4-k9-joint-grade9-full-v1',
              'passed': True, 'source_terms': len(terms),
              'source_records': source_records, 'forward_records': forward_records,
              'visited_full_grade9_keys': len(out),
              'nonzero_full_grade9_keys': len(residual),
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in bindings},
              'boundary': 'Full-coordinate grade-nine replay of the displayed selected-row mixed correction. It does not test the full grade-seven/eight equations, other fourth coefficients or irreducibility.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'nonzero_full_grade9': len(residual), 'visited': len(out)},
                     sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
