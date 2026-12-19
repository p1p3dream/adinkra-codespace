#!/usr/bin/env python3
"""Exact k4 channel image restricted to the recorded grade-four residual rows."""

import argparse
import gzip
import hashlib
import itertools
import json
import math
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_t4_s4_mixed_full_replay_v1 as exact_source
import direct_splitting_coupled_vector_320_t4_s4_selected_defect_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lowering
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
DEFECT = BASE/'coupled_vector_320_t4_s1_grade4_joint_selected_reduce_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def filtered_exact_source(records, exts, transformed, spinor, allowed):
    ext_index = {ext: i for i, ext in enumerate(exts)}
    out = defaultdict(lambda: [0, 0])
    term_l1 = source_records = 0
    for ext in exts:
        paired, metric = old.inverse_form_metric(ext)
        source_rows = records[ext_index[paired]]
        forms = [(form, old.gaussian(complex(value)))
                 for form, value in transformed[ext].items()]
        for radical, active, numerator, denominator in source_rows:
            assert denominator == 1
            mapped = [spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
            labels = tuple(i for i, _ in mapped)
            orientation = old.sign(labels)
            assert orientation
            mask = sum(1 << i for i in labels)
            if mask not in allowed:
                continue
            source_records += 1
            pair = (metric*numerator*orientation, 0)
            for _, value in mapped:
                pair = prior.mul(pair, old.gaussian(complex(*value)))
            for form, external in forms:
                re, im = prior.mul(pair, external)
                slot = out[form, mask]
                slot[0] += re
                slot[1] += im
                term_l1 += abs(re)+abs(im)
    source = {key: tuple(value) for key, value in out.items()
              if value[0] or value[1]}
    return source, term_l1, source_records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('transport_receipt')
    parser.add_argument('branch', choices=('36', '84p', '84n', '126'))
    parser.add_argument('copy', type=int)
    args = parser.parse_args()
    transport_path = Path(args.transport_receipt).resolve()
    transport = json.loads(transport_path.read_text())
    assert transport['passed'] and transport['radical_degree'] == 4
    label = '84' if args.branch in ('84p', '84n') else args.branch
    assert transport['external_type'] == label
    assert args.copy in transport['copies']
    payload = ROOT/transport['payload']
    assert sha(payload) == transport['payload_sha256']
    defect = json.loads(DEFECT.read_text())
    assert defect['passed'] and defect['nonzero_selected_grade4_residual_keys'] == 44529
    defect_payload = ROOT/defect['payload']
    assert sha(defect_payload) == defect['payload_sha256']
    with gzip.open(defect_payload, 'rt') as handle:
        keys = {tuple(row[:3]) for row in json.load(handle)['rows']}
    masks = {mask for _, _, mask in keys}
    allowed = {mask | (1 << beta) for mask in masks
               for beta in range(16, 32) if not (mask >> beta) & 1}
    with gzip.open(payload, 'rt') as handle:
        rows = json.load(handle)['rows']
    j = transport['copies'].index(args.copy)
    source_scale = 1
    for row in rows:
        for item in row[j]:
            source_scale = math.lcm(source_scale, item[3])
    records = exact_source.combine(rows, [(j, source_scale)])
    assert all(item[3] == 1 for row in records for item in row)
    phase_path = ROOT/'docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json'
    phase = json.loads(phase_path.read_text())['abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual_gamma)
    actions = {ext: [[(a, alpha, old.gaussian(value))
                      for a, alpha, value in row] for row in action_rows]
               for ext, action_rows in projected.items()}
    exts = list(itertools.combinations(range(9), lowering.LENGTHS[label]))
    transformed = {ext: old.vector_transport(ext, args.branch) for ext in exts}
    source, assembly_bound, included_records = filtered_exact_source(
        records, exts, transformed, spinor, allowed)
    out = defaultdict(lambda: [0, 0])
    targeted_records = 0
    for (ext, mask), source_pair in source.items():
        remaining = mask & 0xffff0000
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            target = mask ^ bit
            if target not in masks:
                continue
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            for a, alpha, action in actions[ext][beta]:
                key = (a, alpha, target)
                if key not in keys:
                    continue
                re, im = prior.mul(source_pair, action)
                slot = out[key]
                slot[0] += orientation*re
                slot[1] += orientation*im
                targeted_records += 1
    image = [[a, alpha, mask, re, im]
             for (a, alpha, mask), (re, im) in sorted(out.items()) if re or im]
    stem = f'coupled_vector_320_t4_s1_k4_old_{args.branch}_copy{args.copy}_targeted4_v1'
    receipt_path = BASE/f'{stem}.json'
    payload_path = BASE/f'{stem}.json.gz'
    assert not receipt_path.exists() and not payload_path.exists()
    with payload_path.open('wb') as raw:
        with gzip.GzipFile(filename='', mode='wb', fileobj=raw,
                           mtime=0, compresslevel=6) as gz:
            gz.write(json.dumps({'schema': 'coupled-vector-320-t4-s1-k4-old-targeted4-image-payload-v1',
                                 'rows': image}, separators=(',', ':')).encode())
    report = {
        'schema': 'coupled-vector-320-t4-s1-k4-old-targeted4-image-v1',
        'passed': True,
        'branch': args.branch,
        'copy': args.copy,
        'integer_source_scale': source_scale,
        'allowed_source_masks': len(allowed),
        'included_abstract_records': included_records,
        'filtered_source_keys': len(source),
        'filtered_source_assembly_L1_bound': assembly_bound,
        'targeted_forward_records': targeted_records,
        'nonzero_targeted_grade4_image_keys': len(image),
        'payload': str(payload_path.relative_to(ROOT)),
        'payload_sha256': sha(payload_path),
        'bindings': {str(path.relative_to(ROOT)): sha(path)
                     for path in (transport_path, payload, DEFECT,
                                  defect_payload, phase_path, Path(__file__))},
        'boundary': 'Exact k4 image only on 44,529 recorded nonzero grade-four residual rows. Individual k4 columns need not preserve grade three; only exact full-grade-three-null combinations are admissible. Off-support rows and the full selected target remain open.',
    }
    receipt_path.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(receipt_path.relative_to(ROOT)),
                      'sha256': sha(receipt_path),
                      'nonzero': len(image),
                      'filtered_source': len(source)}), flush=True)


if __name__ == '__main__':
    main()
