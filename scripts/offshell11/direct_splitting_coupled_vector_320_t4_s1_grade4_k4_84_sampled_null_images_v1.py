#!/usr/bin/env python3
"""Grade-four residual-row images of sampled grade-three k4 null directions."""

import gzip
import hashlib
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta6_image as sextic

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
KERNEL = BASE/'coupled_vector_320_t4_s1_grade3_k4_84_kernel_v1.json'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'
OUT = BASE/'coupled_vector_320_t4_s1_grade4_k4_84_sampled_null_images_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path, bindings):
    receipt = json.loads(path.read_text())
    assert receipt['passed']
    payload = ROOT/receipt['payload']
    assert sha(payload) == receipt['payload_sha256']
    bindings.extend((path, payload))
    with gzip.open(payload, 'rt') as handle:
        return receipt, json.load(handle)


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    kernel = json.loads(KERNEL.read_text())
    assert kernel['passed']
    bindings = [Path(__file__), Path(sextic.__file__), KERNEL]
    defect, data = load(DEFECT, bindings)
    assert defect['nonzero_selected_grade4_residual_keys'] == 44529
    residual = {tuple(row[:3]): tuple(row[3:]) for row in data['rows']}
    images, scales = {}, {}
    for branch in ('84p', '84n'):
        for copy in range(32):
            path = BASE/f'coupled_vector_320_t4_s1_k4_old_{branch}_copy{copy}_targeted4_v1.json'
            receipt, data = load(path, bindings)
            assert receipt['branch'] == branch and receipt['copy'] == copy
            images[branch, copy] = {tuple(row[:3]): tuple(row[3:])
                                    for row in data['rows']}
            scales[branch, copy] = receipt['integer_source_scale']
    columns, labels, payload_columns = [], [], []
    for branch in ('84p', '84n'):
        for direction in kernel['branches'][branch]['directions']:
            terms = direction['terms']
            common = math.lcm(*(scales[branch, copy] for copy, _ in terms))
            out = defaultdict(lambda: [0, 0])
            for copy, coefficient in terms:
                factor = coefficient*(common//scales[branch, copy])
                for key, pair in images[branch, copy].items():
                    slot = out[key]
                    slot[0] += factor*pair[0]
                    slot[1] += factor*pair[1]
            nonzero = {key: tuple(pair) for key, pair in out.items()
                       if pair[0] or pair[1]}
            label = f"{branch}_null_copy{direction['dependent_copy']}"
            labels.append(label)
            columns.append(nonzero)
            payload_columns.append({
                'label': label,
                'branch': branch,
                'dependent_copy': direction['dependent_copy'],
                'integer_scale_of_null_direction': common,
                'terms': terms,
                'rows': [[a, alpha, mask, re, im]
                         for (a, alpha, mask), (re, im) in sorted(nonzero.items())],
            })
            print(label, len(nonzero), flush=True)
    ranks = {}
    for prime in (65521, 65537):
        rank, _, independent = sextic.rank_with_pivots(columns, prime)
        augmented, _, _ = sextic.rank_with_pivots(columns+[residual], prime)
        ranks[str(prime)] = {
            'sampled_null_image_rank': rank,
            'with_residual': augmented,
            'independent_labels': [labels[j] for j in independent],
        }
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({
                'schema': 'coupled-vector-320-t4-s1-grade4-k4-84-sampled-null-images-payload-v1',
                'columns': payload_columns,
            }, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-grade4-k4-84-sampled-null-images-v1',
        'passed': True,
        'directions': len(columns),
        'labels': labels,
        'nonzero_by_direction': {label: len(column)
                                 for label, column in zip(labels, columns)},
        'ranks': ranks,
        'payload': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'bindings': {str(path.relative_to(ROOT)): sha(path) for path in bindings},
        'boundary': 'Exact images on the 44,529 nonzero grade-four residual rows. These k4 directions are only sampled grade-three nulls, except separately certified full-null singletons 11 and 16. Full grade-three guards and off-support rows remain necessary.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'directions': len(columns),
                      'ranks': ranks}), flush=True)


if __name__ == '__main__':
    main()
