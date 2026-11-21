#!/usr/bin/env python3
"""Exact old k1 image on the complete s2 grade-one spill support."""
import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_third_old_theta8_k2k3_selected_batch_v1 as filtered
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta8_selected_image as screen
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SPILL = BASE/'coupled_vector_320_transverse_third_s2_grade1_spill_v1.json.gz'
SPILL_RECEIPT = BASE/'coupled_vector_320_transverse_third_s2_grade1_spill_v1.json'
OUT = BASE/'coupled_vector_320_transverse_third_s2_grade1_k1_screen_v1.json'
PAYLOAD = BASE/'coupled_vector_320_transverse_third_s2_grade1_k1_screen_v1.json.gz'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    receipt = json.loads(SPILL_RECEIPT.read_text())
    assert receipt['passed'] and receipt['nonzero_full_grade1_spill_keys'] == 33184
    assert sha(SPILL) == receipt['payload_sha256']
    with gzip.open(SPILL, 'rt') as handle:
        rows = json.load(handle)['rows']
    assert len(rows) == 33184
    keys = {(a, alpha, mask) for a, alpha, mask, _, _ in rows}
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
    actions = sextic.projected_actions(gamma, c, metric, dual)
    labels, columns = [], []
    bindings = [SPILL, SPILL_RECEIPT, phase_path, Path(__file__)]
    for label in ('36', '84', '126'):
        path = BASE/f'coupled_third_old_theta8_transport_k1_{label}_v1.json'
        receipt = json.loads(path.read_text())
        assert receipt['passed'] and receipt['k'] == 1 and receipt['label'] == label
        binary = ROOT/receipt['payload']
        assert sha(binary) == receipt['payload_sha256']
        with gzip.open(binary, 'rt') as handle:
            abstract = json.load(handle)['rows']
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
        for branch in (('84p', '84n') if label == '84' else (label,)):
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            for j, copy in enumerate(receipt['copies']):
                source = filtered.filtered_source([row[j] for row in abstract], exts,
                                                  transformed, spinor, allowed)
                image = screen.image(source, actions, keys, masks)
                labels.append((1, branch, copy))
                columns.append(image)
                print(branch, copy, len(source), len(image), flush=True)
        bindings.extend((path, binary))
    assert len(columns) == 15
    rhs = {(a, alpha, mask): (re, im) for a, alpha, mask, re, im in rows}
    ranks = {str(prime): [sextic.rank_with_pivots(columns, prime)[0],
                          sextic.rank_with_pivots(columns+[rhs], prime)[0]]
             for prime in (65521, 65537)}
    encoded = json.dumps({'schema': 'coupled-vector-320-s2-grade1-k1-screen-payload-v1',
                          'labels': labels,
                          'columns': [[[a, alpha, mask, re, im]
                                       for (a, alpha, mask), (re, im) in sorted(col.items())]
                                      for col in columns],
                          'rhs': rows}, separators=(',', ':')).encode()
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as compressed:
            compressed.write(encoded)
    report = {'schema': 'coupled-vector-320-s2-grade1-k1-screen-v1',
              'passed': True, 'old_k1_channels': len(columns),
              'complete_spill_rows': len(keys),
              'two_prime_image_augmented_ranks': ranks,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(p.relative_to(ROOT)): sha(p) for p in bindings},
              'boundary': 'Exact image on all nonzero grade-one spill keys for old k1 channels. Off-support spill, grade-zero effects and the complete joint lift remain separate.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'payload_bytes': PAYLOAD.stat().st_size}), flush=True)

if __name__ == '__main__':
    main()
