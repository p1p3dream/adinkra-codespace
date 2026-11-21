#!/usr/bin/env python3
"""Test both vector-parent k1 channels on the complete s2 grade-one spill."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
OLD = BASE/'coupled_vector_320_transverse_third_s2_grade1_k1_screen_v1.json'
VECTOR = BASE/'coupled_vector_320_theta8_vector_descent_k1_v1.json'
SPILL = BASE/'coupled_vector_320_transverse_third_s2_grade1_spill_v1.json.gz'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade1_vector_k1_screen_v1.json'
PAYLOAD = BASE/'coupled_vector_320_transverse_third_s2_grade1_vector_k1_screen_v1.json.gz'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    old_receipt = json.loads(OLD.read_text())
    vector_receipt = json.loads(VECTOR.read_text())
    assert old_receipt['passed'] and vector_receipt['passed'] and vector_receipt['copies'] == 2
    old_binary = ROOT/old_receipt['payload']
    vector_binary = ROOT/vector_receipt['payload']
    assert sha(old_binary) == old_receipt['payload_sha256']
    assert sha(vector_binary) == vector_receipt['payload_sha256']
    with gzip.open(old_binary, 'rt') as handle:
        old_payload = json.load(handle)
    with gzip.open(vector_binary, 'rt') as handle:
        rows = json.load(handle)['rows']
    with gzip.open(SPILL, 'rt') as handle:
        spill = json.load(handle)['rows']
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in spill}
    masks = {mask for _, _, mask in keys}
    allowed = {mask|(1<<beta) for mask in masks
               for beta in range(32) if not(mask>>beta&1)
               and ((mask|(1<<beta))&65535).bit_count() == 1}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c@x@(-c) for x in gamma]
    actions = {}
    for ext in range(2, 11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected, _ = jet.project(raw, dual, metric)
        actions[ext] = [[(a, alpha, complex(projected[a][alpha, beta]))
                         for a in range(11) for alpha in range(32)
                         if projected[a][alpha, beta]] for beta in range(32)]
    exts = [(i,) for i in range(9)]
    transformed = {ext: {2+axis: coefficient
                         for axis, coefficient in adapter.vector_numerators(ext[0])}
                   for ext in exts}
    vector_columns = []
    for copy in range(2):
        abstract = [row[copy] for row in rows]
        source = filtered.filtered_source(abstract, exts, transformed, spinor, allowed)
        image = screen.image(source, actions, keys, masks)
        vector_columns.append(image)
        print(copy, len(source), len(image), flush=True)
    old_columns = [{(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in row}
                   for row in old_payload['columns']]
    rhs = {(a, alpha, mask): (re, im) for a, alpha, mask, re, im in spill}
    ranks = {}
    for prime in (65521, 65537):
        a = sextic.rank_with_pivots(old_columns+vector_columns, prime)[0]
        b = sextic.rank_with_pivots(old_columns+vector_columns+[rhs], prime)[0]
        ranks[str(prime)] = [a, b]
    encoded = json.dumps({'schema': 'coupled-vector-320-s2-grade1-vector-k1-screen-payload-v1',
                          'columns': [[[a, alpha, mask, re, im]
                                       for (a, alpha, mask), (re, im) in sorted(col.items())]
                                      for col in vector_columns]}, separators=(',', ':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as compressed:
            compressed.write(encoded)
    report = {'schema': 'coupled-vector-320-s2-grade1-vector-k1-screen-v1',
              'passed': True, 'old_k1_channels': len(old_columns),
              'vector_k1_channels': len(vector_columns),
              'complete_spill_rows': len(keys),
              'two_prime_image_augmented_ranks': ranks,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(p.relative_to(ROOT)): sha(p)
                           for p in (OLD, old_binary, VECTOR, vector_binary,
                                     SPILL, phase_path, Path(__file__))},
              'boundary': 'Exact old-plus-vector k1 image on all nonzero grade-one spill keys. A rank increment is only modular evidence without a complete characteristic-zero upper bound; higher source grades and lower-order freedom remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'payload_bytes': PAYLOAD.stat().st_size}), flush=True)

if __name__ == '__main__':
    main()
