#!/usr/bin/env python3
"""Reverse-indexed selected target image for one old theta8 transport batch."""

import argparse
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
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_theta2_third_selected_defect_sparse_v1.json.gz'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def filtered_source(records, exts, transformed, spinor, allowed):
    out = defaultdict(complex)
    for ext, terms in zip(exts, records):
        paired, metric = prior.inverse_form_metric(ext)
        # Records are indexed by the inverse external-form metric.
        source_rows = records[exts.index(paired)]
        assert terms is not None
        for radical, active, numerator, denominator in source_rows:
            mapped = [spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
            labels = tuple(i for i, _ in mapped)
            orientation = prior.sign(labels)
            if not orientation:
                continue
            mask = sum(1 << i for i in labels)
            if mask not in allowed:
                continue
            value = metric*numerator/denominator*orientation
            for _, coefficient in mapped:
                value *= complex(*coefficient)
            for form, external_value in transformed[ext].items():
                out[(form, mask)] += value*external_value
    return {key: value for key, value in out.items() if value}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('receipt', help='Existing theta8 transport receipt path')
    args = parser.parse_args()
    receipt_path = Path(args.receipt).resolve()
    receipt = json.loads(receipt_path.read_text())
    assert receipt['passed'] and not receipt.get('skipped_by_structural_support')
    k, label = receipt['k'], receipt['label']
    assert k in (2, 3)
    payload_path = ROOT/receipt['payload']
    assert sha(payload_path) == receipt['payload_sha256']
    stem = receipt_path.stem
    out = BASE/f'coupled_third_selected_{stem}_v1.json'
    binary = BASE/f'coupled_third_selected_{stem}_v1.json.gz'
    assert not out.exists() and not binary.exists()
    with gzip.open(payload_path, 'rt') as handle:
        abstract = json.load(handle)['rows']
    with gzip.open(DEFECT, 'rt') as handle:
        defect = json.load(handle)
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in defect['rows']}
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(32) if not(mask >> beta & 1)
               and ((mask | (1 << beta)) & 0xffff).bit_count() == k}
    phase = json.loads((ROOT/'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
    branches = ('84p', '84n') if label == '84' else (label,)
    records = []
    for branch in branches:
        transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
        for j, copy in enumerate(receipt['copies']):
            rows = [row[j] for row in abstract]
            source = filtered_source(rows, exts, transformed, spinor, allowed)
            image = screen.image(source, actions, keys, masks)
            records.append({'k': k, 'branch': branch, 'copy': copy,
                            'filtered_source_support': len(source),
                            'selected_image_support': len(image),
                            'rows': [[a, alpha, mask, pair[0], pair[1]]
                                     for (a, alpha, mask), pair in sorted(image.items())]})
            print(k, branch, copy, len(source), len(image), flush=True)
    encoded = json.dumps({'schema': 'direct-splitting-coupled-third-old-theta8-k2k3-selected-batch-payload-v1',
                          'columns': records}, separators=(',', ':')).encode()
    with binary.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(encoded)
    report = {
        'schema': 'direct-splitting-coupled-third-old-theta8-k2k3-selected-batch-v1',
        'passed': True,
        'k': k,
        'label': label,
        'copies': receipt['copies'],
        'branches': list(branches),
        'target_keys': len(keys),
        'allowed_source_masks': len(allowed),
        'filtered_source_support': [x['filtered_source_support'] for x in records],
        'selected_image_support': [x['selected_image_support'] for x in records],
        'payload': str(binary.relative_to(ROOT)),
        'payload_sha256': sha(binary),
        'bindings': {str(p.relative_to(ROOT)): sha(p)
                     for p in (receipt_path, payload_path, DEFECT, Path(__file__))},
        'boundary': ('Reverse-indexed exact selected rows for one k2/k3 '
                     'old theta8 source batch. The complete combined '
                     'third-order gate, vector theta8 columns, and '
                     'off-support rows remain open.'),
    }
    out.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(out.relative_to(ROOT)), 'sha256': sha(out),
                      'payload_bytes': binary.stat().st_size}))


if __name__ == '__main__':
    main()
