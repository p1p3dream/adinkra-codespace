#!/usr/bin/env python3
"""Full target grade-one image of the fixed fourth-order correction."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from math import lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as source_ops
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_coupled_vector_320_t4_s2_selected_defect_v1 as defect_ops
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SOLUTION = BASE / 'coupled_vector_320_t4_s2_on_s1_channel_screen_v1.json'
DELTA = BASE / 'coupled_vector_320_t4_s2_grade4_holdout_joint_79_exact_v1.json'
FIT = BASE / 'coupled_vector_320_t4_s2_joint_grade45_incremental_95f666cd014a_v2_exact_v2.json'
DEFECT = BASE / 'coupled_vector_320_t4_s2_selected_defect_v1.json'
MANIFEST = BASE / 'coupled_vector_320_t4_cubic_source_manifest_v1.json'
TRANSPORT = BASE / 'coupled_vector_320_t4_s0_old_transport_k2_84_0_13_v1.json'
OUT = BASE / 'coupled_vector_320_t4_s2_grade1_full_target_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    solution = json.loads(SOLUTION.read_text())
    delta = json.loads(DELTA.read_text())
    fit = json.loads(FIT.read_text())
    defect = json.loads(DEFECT.read_text())
    manifest = json.loads(MANIFEST.read_text())
    transport = json.loads(TRANSPORT.read_text())
    assert all(item['passed'] for item in (solution, delta, fit, defect,
                                         manifest, transport))
    assert fit['mode'] == 'exact_fit' and fit['exact_zero']
    assert defect['selected_nonzero_by_radical_grade'].get('1', 0) == 0
    assert all(term[1] >= 2 for power in ('1', '2')
               for term in manifest['terms'][power])
    terms = {term['label']: Fraction(*term['coefficient'])
             for term in solution['nonzero_terms']
             if term['label'].startswith('old_k2_')}
    assert set(terms) == {f'old_k2_84p_copy{i}' for i in range(13)}
    assert not any(term['label'].startswith('old_k2_') for term in delta['terms'])
    assert not any(term['label'].startswith('old_k2_') for term in fit['terms'])
    common = lcm(*(value.denominator for value in terms.values()))
    weighted = [(copy, int(common * terms[f'old_k2_84p_copy{copy}']))
                for copy in range(13)]
    payload = ROOT / transport['payload']
    assert sha(payload) == transport['payload_sha256']
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    records = source_ops.combine(rows, weighted)
    exts = list(itertools.combinations(range(9), lowering.LENGTHS['84']))
    transformed = {ext: old.vector_transport(ext, '84p') for ext in exts}
    phase_path = ROOT / 'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    source, bound = source_ops.exact_source_column(records, exts, transformed, spinor)
    assert all((mask & 0xffff).bit_count() == 2 for _, mask in source)
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in action_rows]
               for ext, action_rows in projected.items()}
    out = defaultdict(lambda: [0, 0])
    forward = 0
    for (ext, mask), pair in source.items():
        low = mask & 0xffff
        while low:
            bit = low & -low
            beta = bit.bit_length() - 1
            low ^= bit
            target = mask ^ bit
            orientation = -1 if (mask & (bit - 1)).bit_count() & 1 else 1
            for a, alpha, action in actions[ext][beta]:
                forward += 1
                re, im = prior.mul(pair, action)
                slot = out[a, alpha, target]
                slot[0] += orientation * re
                slot[1] += orientation * im
    first_nonzero = []
    nonzero_count = 0
    for key, pair in out.items():
        if any(pair):
            nonzero_count += 1
            if len(first_nonzero) < 8:
                first_nonzero.append([*key, *pair])
    report = {
        'schema': 'coupled-vector-320-t4-s2-grade1-full-target-v1',
        'passed': True,
        'exact_zero': nonzero_count == 0,
        'nonzero_keys': nonzero_count,
        'first_nonzero': first_nonzero,
        'integer_source_multiplier': common,
        'source_keys': len(source),
        'source_assembly_L1_bound': bound,
        'forward_records': forward,
        'target_keys_visited': len(out),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in
                     (Path(__file__), SOLUTION, DELTA, FIT, DEFECT, MANIFEST,
                      TRANSPORT, Path(defect_ops.__file__),
                      payload, phase_path, Path(source_ops.__file__),
                      Path(prior.__file__), Path(old.__file__),
                      Path(lowering.__file__), Path(sextic.__file__),
                      Path(scalar.__file__), Path(cd.__file__))},
        'boundary': ('Full target grade-one image of the only eligible k2 '
                     'correction source. The cubic manifest has minimum radical '
                     'grade two for both momentum axes, and its fourth-order '
                     'defect construction only adds a theta position, so the '
                     'uncorrected full target has no grade-one row. Sources k3 '
                     'and higher cannot reach grade one under one derivative.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'exact_zero': nonzero_count == 0,
                      'nonzero_keys': nonzero_count,
                      'target_keys_visited': len(out)}), flush=True)


if __name__ == '__main__':
    main()
