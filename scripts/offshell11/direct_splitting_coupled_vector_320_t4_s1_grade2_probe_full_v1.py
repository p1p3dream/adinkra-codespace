#!/usr/bin/env python3
"""Full grade-two replay of the 25-column old-k3 probe candidate."""

import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_coupled_vector_320_t4_s1_grade2_old_k3_probe_v1 as probe
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade2_full_v1.json'
SOLUTION = BASE/'coupled_vector_320_t4_s1_grade2_probe_exact_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade2_probe_full_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    defect = json.loads(DEFECT.read_text())
    solution = json.loads(SOLUTION.read_text())
    assert defect['passed'] and solution['passed']
    assert defect['nonzero_full_grade2_residual_keys'] == 2355840
    defect_payload = ROOT/defect['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    scale = math.lcm(*(item['coefficient'][1] for item in solution['solution_terms']))
    assert scale == 1903
    out = defaultdict(lambda: [0, 0])
    for a, alpha, mask, re, im in defect_rows:
        out[a, alpha, mask] = [-scale*re, -scale*im]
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
    bindings = {DEFECT, defect_payload, SOLUTION, phase_path, Path(__file__),
                Path(exact_source.__file__), Path(probe.__file__)}
    grouped = defaultdict(list)
    for item in solution['solution_terms']:
        k, branch, copy = item['channel']
        assert k == 3 and branch in ('36', '126')
        group = (branch, 0 if branch == '36' else 0 if copy < 5 else 5)
        weighted = scale*Fraction(*item['coefficient'])
        assert weighted.denominator == 1
        grouped[group].append((copy, weighted))
    assert set(grouped) == {('36', 0), ('126', 0), ('126', 5)}
    source_keys = forward_records = 0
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
        indexed = [(transport['copies'].index(copy), value)
                   for copy, value in terms]
        records = exact_source.combine(rows, indexed)
        assert all(item[3] == 1 for row in records for item in row)
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[branch]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source, assembly_bound = exact_source.exact_source_column(records, exts,
                                                                    transformed, spinor)
        source_keys += len(source)
        for (ext, mask), source_pair in source.items():
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                target = mask ^ bit
                if (target & 0xffff).bit_count() != 2:
                    continue
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                for a, alpha, action in actions[ext][beta]:
                    re, im = prior.mul(source_pair, action)
                    slot = out[a, alpha, target]
                    slot[0] += orientation*re
                    slot[1] += orientation*im
                    forward_records += 1
        stats.append({'branch': branch, 'start': start, 'stop': stop,
                      'terms': len(terms), 'source_keys': len(source),
                      'source_assembly_L1_bound': assembly_bound})
        bindings.update((transport_path, transport_payload))
        print('group', branch, start, stop, 'source', len(source),
              'visited', len(out), flush=True)
        del source
    residual = [[a, alpha, mask, re, im]
                for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    probe_residual = sum(probe.probe_selected(a, alpha, mask)
                         for a, alpha, mask, _, _ in residual)
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-grade2-probe-full-payload-v1',
                                 'rows': residual}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s1-grade2-probe-full-v1',
              'passed': True, 'grade2_zero': not residual,
              'integer_multiplier_of_prior_grade2_residual': scale,
              'source_terms': len(solution['solution_terms']),
              'source_keys': source_keys, 'forward_records': forward_records,
              'visited_full_target_keys': len(out),
              'nonzero_full_grade2_residual_keys': len(residual),
              'probe_modulus_256_residual_nonzero_keys': probe_residual,
              'stats': stats, 'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
              'boundary': 'Full grade-two replay of one 1/256-derived candidate. A nonzero off-probe residual is not a nonexistence result. Grade-three spill and other fourth coefficients remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'grade2_zero': not residual, 'nonzero': len(residual),
                      'visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
