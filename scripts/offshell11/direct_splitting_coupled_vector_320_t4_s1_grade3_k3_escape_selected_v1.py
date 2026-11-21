#!/usr/bin/env python3
"""Exact k3 escape image on the nonzero grade-three residual probe rows."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
CANDIDATE = BASE/'coupled_vector_320_t4_s1_grade2_k3_dual_escape_v1.json'
FULL = BASE/'coupled_vector_320_t4_s1_grade2_k3_dual_escape_full_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade3_probe_residual_v1.json'
DUAL = BASE/'coupled_vector_320_t4_s1_grade3_old84_dual_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade3_k3_escape_selected_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    candidate = json.loads(CANDIDATE.read_text())
    full = json.loads(FULL.read_text())
    defect = json.loads(DEFECT.read_text())
    dual = json.loads(DUAL.read_text())
    assert candidate['passed'] and full['passed'] and full['full_grade2_image_zero']
    assert defect['passed'] and dual['passed']
    defect_payload = ROOT/defect['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        keys = {(a, alpha, mask) for a, alpha, mask, _, _ in json.load(handle)['rows']}
    assert len(keys) == 26792
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not mask >> beta & 1
               and ((mask | (1 << beta)) & 0xffff).bit_count() == 3}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    old_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in rows]
               for ext, rows in old_actions.items()}
    grouped = defaultdict(list)
    for term in candidate['solution_terms']:
        k, branch, copy = term['channel']
        assert k == 3 and branch in ('36', '126')
        start = 0 if branch == '36' or copy < 5 else 5
        grouped[branch, start].append((copy, term['coefficient']))
    assert set(grouped) == {('36', 0), ('126', 0), ('126', 5)}
    out = defaultdict(lambda: [0, 0])
    bindings = {CANDIDATE, FULL, DEFECT, defect_payload, DUAL,
                phase_path, Path(__file__), Path(exact_source.__file__)}
    source_keys = allowed_source_keys = selected_records = 0
    stats = []
    for (branch, start), terms in sorted(grouped.items()):
        stop = 15 if branch == '36' else start+5
        transport_path = BASE/f'coupled_vector_320_t4_s0_old_transport_k3_{branch}_{start}_{stop}_v1.json'
        transport = json.loads(transport_path.read_text())
        assert transport['passed']
        transport_payload = ROOT/transport['payload']
        assert sha(transport_payload) == transport['payload_sha256']
        with gzip.open(transport_payload, 'rt') as handle:
            rows = json.load(handle)['rows']
        indexed = [(transport['copies'].index(copy), coefficient)
                   for copy, coefficient in terms]
        records = exact_source.combine(rows, indexed)
        assert all(item[3] == 1 for row in records for item in row)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[branch]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source, bound = exact_source.exact_source_column(records, exts,
                                                          transformed, spinor)
        source_keys += len(source)
        for (ext, mask), source_pair in source.items():
            if mask not in allowed:
                continue
            allowed_source_keys += 1
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                target = mask ^ bit
                if target not in masks:
                    continue
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                for a, alpha, action in actions[ext][beta]:
                    key = (a, alpha, target)
                    if key not in keys:
                        continue
                    re, im = prior.mul(source_pair, action)
                    slot = out[key]
                    slot[0] += orientation*re
                    slot[1] += orientation*im
                    selected_records += 1
        bindings.update((transport_path, transport_payload))
        stats.append({'branch': branch, 'copies': [copy for copy, _ in terms],
                      'source_keys': len(source),
                      'source_assembly_L1_bound': bound})
        print('group', branch, start, 'source', len(source),
              'image_keys', len(out), flush=True)
        del source
    image = {key: tuple(pair) for key, pair in out.items() if pair[0] or pair[1]}
    response = sum(weight*image.get((a, alpha, mask), (0, 0))[component]
                   for a, alpha, mask, component, weight in dual['dual_terms'])
    assert response == candidate['grade3_dual_response']
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade3-k3-escape-selected-payload-v1',
                                 'rows': [[*key, *pair] for key, pair in sorted(image.items())]},
                                separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade3-k3-escape-selected-v1',
        'passed': True,
        'selected_original_residual_keys': len(keys),
        'nonzero_image_on_original_residual_keys': len(image),
        'source_keys': source_keys,
        'allowed_source_keys': allowed_source_keys,
        'selected_forward_records': selected_records,
        'exact_dual_response': response,
        'stats': stats,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact image only on originally nonzero 1/256 grade-three residual rows. Zero-original-residual rows, full grade three, k4 adjustment and grade four remain open.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'image_keys': len(image), 'dual_response': response}), flush=True)


if __name__ == '__main__':
    main()
