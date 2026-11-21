#!/usr/bin/env python3
"""Project complete k0/k1 old theta8 sources onto new theta7 sample rows."""

import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE / 'coupled_vector_320_theta2_third_selected_defect_sparse_v1.json.gz'
OUT = BASE / 'coupled_third_old_theta8_k0k1_selected_image_v1.json'
PAYLOAD = BASE / 'coupled_third_old_theta8_k0k1_selected_image_sparse_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    with gzip.open(DEFECT, 'rt') as handle:
        defect = json.load(handle)
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in defect['rows']}
    masks = {mask for _, _, mask in keys}
    assert len(keys) == 13455
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    records = []
    bindings = [DEFECT, Path(__file__)]
    for k in (0, 1):
        for label in ('36', '84', '126'):
            stem = f'coupled_third_old_theta8_transport_k{k}_{label}_v1'
            receipt_path = BASE/f'{stem}.json'
            if not receipt_path.exists():
                assert k == 0 and label == '36'
                continue
            receipt = json.loads(receipt_path.read_text())
            assert receipt['passed']
            payload_path = ROOT/receipt['payload']
            assert sha(payload_path) == receipt['payload_sha256']
            bindings.extend([receipt_path, payload_path])
            with gzip.open(payload_path, 'rt') as handle:
                abstract = json.load(handle)['rows']
            branches = ('84p', '84n') if label == '84' else (label,)
            length = lowering.LENGTHS[label]
            exts = list(itertools.combinations(range(9), length))
            for branch in branches:
                transformed = {ext: prior.vector_transport(ext, branch)
                               for ext in exts}
                for j, copy in enumerate(receipt['copies']):
                    source = prior.source_column([row[j] for row in abstract],
                                                 exts, transformed, spinor)
                    image = screen.image(source, actions, keys, masks)
                    records.append({'k': k, 'branch': branch, 'copy': copy,
                                    'source_support': len(source),
                                    'selected_support': len(image),
                                    'rows': [[a, alpha, mask, pair[0], pair[1]]
                                             for (a, alpha, mask), pair
                                             in sorted(image.items())]})
                    print('processed', k, branch, copy,
                          'source', len(source), 'image', len(image), flush=True)
    assert len(records) == 18
    encoded = json.dumps({'schema': 'direct-splitting-coupled-third-old-theta8-k0k1-selected-image-sparse-v1',
                          'columns': records}, separators=(',', ':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(encoded)
    report = {
        'schema': 'direct-splitting-coupled-third-old-theta8-k0k1-selected-image-v1',
        'passed': True,
        'source_columns': len(records),
        'selected_target_keys': len(keys),
        'source_support_by_column': [row['source_support'] for row in records],
        'selected_image_support_by_column': [row['selected_support'] for row in records],
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
        'boundary': ('Exact sampled image of all old k0/k1 theta8 channels '
                     'on the fixed third defect support. k2/k3 old channels, '
                     'vector theta8 channels, off-support target rows and '
                     'earlier correction freedom remain open.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'columns': len(records),
                      'payload_bytes': PAYLOAD.stat().st_size}))


if __name__ == '__main__':
    main()
