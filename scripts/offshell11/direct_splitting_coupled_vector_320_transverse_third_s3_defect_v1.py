#!/usr/bin/env python3
"""Selected exact-representable s^3 theta7 defect from the pure transverse lift."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
SELECTED = BASE / 'coupled_vector_320_transverse_pure_second_exact_v1.json'
OUT = BASE / 'coupled_vector_320_transverse_third_s3_defect_v1.json'
PAYLOAD = BASE / 'coupled_vector_320_transverse_third_s3_defect_sparse_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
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
    momentum = c@g[6]
    paction = [[(rho, complex(momentum[beta, rho]))
                for rho in range(32) if momentum[beta, rho]]
               for beta in range(32)]
    out = defaultdict(complex)
    records = 0
    selected_records = 0
    for step, (j, numerator, denominator) in enumerate(
            selected['nonzero_old_fourform_theta6_terms'], 1):
        branch, degree, copy = labels[j]
        label = branch[:2] if branch.startswith('84') else branch
        index = receipt['modules'][label]['copy_labels'].index([degree, copy])
        length = lowering.transport.LENGTHS[label]
        exts = list(itertools.combinations(range(9), length))
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        source = prior.source_column([row[index] for row in payload[label]],
                                     exts, transformed, spinor)
        assert 165 % denominator == 0
        factor = numerator * (165 // denominator)
        for (ext, mask), value in source.items():
            for beta in range(32):
                for rho, pvalue in paction[beta]:
                    if mask >> rho & 1:
                        continue
                    orientation = -1 if (mask & ((1 << rho)-1)).bit_count() & 1 else 1
                    septic = mask | (1 << rho)
                    for a, alpha, coefficient in actions[ext][beta]:
                        records += 1
                        if sextic.selected(a, alpha, septic):
                            out[(a, alpha, septic)] += factor*value*pvalue*orientation*coefficient
                            selected_records += 1
        print('processed', step, 'sample_keys', len(out), flush=True)
        del source
    result = {key: prior.gaussian(value) for key, value in out.items() if value}
    by_radical = Counter((mask & 0xffff).bit_count() for _, _, mask in result)
    payload_out = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-defect-sparse-v1',
        'integer_scale': 165*5760,
        'selection_rule': 'splitmix64 target key residue zero modulo 32',
        'rows': [[a, alpha, mask, pair[0], pair[1]]
                 for (a, alpha, mask), pair in sorted(result.items())],
    }
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps(payload_out, separators=(',', ':')).encode())
    report = {
        'schema': 'direct-splitting-coupled-vector-320-transverse-third-s3-defect-v1',
        'passed': True,
        'integer_scale': 165*5760,
        'forward_records': records,
        'selected_forward_records': selected_records,
        'selected_nonzero_target_keys': len(result),
        'selected_nonzero_by_radical_degree': dict(sorted(by_radical.items())),
        'maximum_absolute_selected_coefficient': max(
            max(abs(x) for x in pair) for pair in result.values()),
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (SELECTED, lowering.PAYLOAD,
                               BASE/'coupled_vector_320_transverse_pure_second_full_v1.json',
                               Path(__file__))},
        'boundary': ('Selected third-order s-cubed theta7 defect from the '
                     'known pure transverse second correction. No theta8 '
                     'image solve, full third lift, or physical quotient is claimed.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'selected_keys': len(result), 'radical': dict(by_radical)}))


if __name__ == '__main__':
    main()
