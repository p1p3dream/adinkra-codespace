#!/usr/bin/env python3
"""Full theta5 forward replay of the selected exact theta6 correction."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SELECTED = BASE / 'coupled_vector_320_theta2_second_selected_exact_v1.json'
DEFECT = BASE / 'coupled_vector_320_theta2_second_defect_sparse_v1.json.gz'
OUT = BASE / 'coupled_vector_320_theta2_second_full_forward_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    selected = json.loads(SELECTED.read_text())
    assert selected['passed']
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    receipt = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    out = defaultdict(complex)
    terms = selected['nonzero_old_fourform_theta6_terms']
    assert len(terms) == 10 and all(55 % denominator == 0
                                    for _, _, denominator in terms)
    source_records = 0
    forward_records = 0
    for step, (j, numerator, denominator) in enumerate(terms, 1):
        branch, degree, copy = labels[j]
        label = branch[:2] if branch.startswith('84') else branch
        index = receipt['modules'][label]['copy_labels'].index([degree, copy])
        length = lowering.transport.LENGTHS[label]
        exts = list(itertools.combinations(range(9), length))
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        source = prior.source_column([row[index] for row in payload[label]],
                                     exts, transformed, spinor)
        factor = numerator*(55//denominator)
        source_records += len(source)
        for (ext, mask), value in source.items():
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                target = mask ^ bit
                for a, alpha, action in actions[ext][beta]:
                    out[(a, alpha, target)] += factor*value*orientation*action
                    forward_records += 1
        print('processed', step, 'source', len(source),
              'target_keys', len(out), flush=True)
        del source
    correction = {key: prior.gaussian(value) for key, value in out.items() if value}
    with gzip.open(DEFECT, 'rt') as handle:
        defect_rows = json.load(handle)['rows']
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in defect_rows}
    union = set(correction)|set(defect)
    mismatch = []
    for key in union:
        x = correction.get(key, (0, 0))
        y = defect.get(key, (0, 0))
        value = x[0]+55*y[0], x[1]+55*y[1]
        if value != (0, 0):
            mismatch.append([list(key), list(value)])
            if len(mismatch) == 8:
                break
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-second-full-forward-v1',
        'passed': not mismatch,
        'correction_scale_relative_to_defect': 55,
        'old_fourform_theta6_terms': len(terms),
        'source_records': source_records,
        'forward_records': forward_records,
        'correction_target_keys': len(correction),
        'defect_target_keys': len(defect),
        'full_union_keys_checked': len(union),
        'mismatch_examples': mismatch,
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (SELECTED, DEFECT, lowering.PAYLOAD,
                               sextic.OUT, Path(__file__))},
        'boundary': ('Full physical target replay of the one fixed second-order '
                     'correction. If passed, it establishes only the theta2 '
                     'through theta6 lift of the specified coupled parent, '
                     'not later momentum orders, gauge quotient or off-shell '
                     'closure.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'passed': report['passed'], 'keys': len(union),
                      'mismatch_examples': mismatch[:2]}))


if __name__ == '__main__':
    main()
