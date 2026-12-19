#!/usr/bin/env python3
"""Selected grade-zero old-parent screen for the fixed-null fourth defect."""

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
DEFECT = BASE/'coupled_vector_320_t4_s0_defect_full_v1.json'
OUT = BASE/'coupled_vector_320_t4_s0_grade0_old_screen_v1.json'
PAYLOAD = OUT.with_suffix('.json.gz')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = old.gaussian(value)
    return abs(re)+abs(im)


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    defect_receipt = json.loads(DEFECT.read_text())
    assert defect_receipt['passed']
    defect_payload = ROOT/defect_receipt['payload']
    assert sha(defect_payload) == defect_receipt['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        all_rows = json.load(handle)['rows']
    selected = [row for row in all_rows
                if (row[2] & 0xffff).bit_count() == 0
                and sextic.selected(*row[:3])]
    defect = {(a, alpha, mask): (re, im)
              for a, alpha, mask, re, im in selected}
    assert selected and len(defect) == len(selected)
    keys = set(defect)
    masks = {mask for _, _, mask in keys}
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    max_action = max(norm(value) for rows in actions.values()
                     for row in rows for _, _, value in row)
    columns = []
    stats = []
    bindings = [DEFECT, defect_payload, phase_path, Path(__file__)]
    for k, label, count in ((0, '36', 1), (0, '84', 1),
                            (1, '36', 3), (1, '84', 4), (1, '126', 4)):
        receipt_path = BASE/f'coupled_vector_320_t4_s0_old_transport_k{k}_{label}_0_{count}_v1.json'
        receipt = json.loads(receipt_path.read_text())
        assert receipt['passed'] and receipt['radical_degree'] == k
        payload_path = ROOT/receipt['payload']
        assert sha(payload_path) == receipt['payload_sha256']
        with gzip.open(payload_path, 'rt') as handle:
            abstract = json.load(handle)['rows']
        allowed = {mask | (1 << beta) for mask in masks
                   for beta in range(32) if not mask >> beta & 1
                   and ((mask | (1 << beta)) & 0xffff).bit_count() == k}
        exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
        for branch in (('84p', '84n') if label == '84' else (label,)):
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            for j, copy in enumerate(receipt['copies']):
                source = filtered.filtered_source([row[j] for row in abstract],
                                                  exts, transformed, spinor, allowed)
                bound = sum(norm(value) for value in source.values())*max_action
                assert bound < 2**53
                image = screen.image(source, actions, keys, masks)
                columns.append({'k': k, 'branch': branch, 'copy': copy,
                                'rows': [[a, alpha, mask, re, im]
                                         for (a, alpha, mask), (re, im) in sorted(image.items())]})
                stats.append({'k': k, 'branch': branch, 'copy': copy,
                              'filtered_source_support': len(source),
                              'selected_image_support': len(image),
                              'target_intermediate_L1_bound': bound})
                print('column', k, branch, copy, len(source), len(image), flush=True)
        bindings.extend((receipt_path, payload_path))
    assert len(columns) == 18
    column_maps = [{(a, alpha, mask): (re, im)
                    for a, alpha, mask, re, im in column['rows']}
                   for column in columns]
    ranks = {}
    for prime in (65521, 65537):
        rank, _, _ = sextic.rank_with_pivots(column_maps, prime)
        augmented, _, _ = sextic.rank_with_pivots(column_maps+[defect], prime)
        ranks[str(prime)] = {'old_image': rank, 'with_defect': augmented}
    assert ranks['65521'] == ranks['65537']
    with PAYLOAD.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s0-grade0-old-screen-payload-v1',
                                 'columns': columns}, separators=(',', ':')).encode())
    report = {'schema': 'coupled-vector-320-t4-s0-grade0-old-screen-v1',
              'passed': True, 'selected_grade0_defect_keys': len(keys),
              'old_correction_columns': len(columns),
              'ranks': ranks, 'stats': stats,
              'payload': str(PAYLOAD.relative_to(ROOT)),
              'payload_sha256': sha(PAYLOAD),
              'bindings': {str(path.relative_to(ROOT)): sha(path)
                           for path in bindings},
              'boundary': 'Necessary selected grade-zero old-parent screen only. Vector channels, adjacent-grade spill, all full coordinates and the fourth-order correction remain open.'}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'selected_keys': len(keys), 'ranks': ranks}, sort_keys=True))


if __name__ == '__main__':
    main()
