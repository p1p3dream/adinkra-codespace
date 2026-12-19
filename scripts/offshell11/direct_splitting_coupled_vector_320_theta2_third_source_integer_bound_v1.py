#!/usr/bin/env python3
"""Dyadic source-assembly exactness bound for the full third-order replay."""

import gzip
import hashlib
import itertools
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_fourform330_d1_320_theta4_image as prior
import direct_splitting_fourform330_d1_320_theta6_lowering as lower6
import direct_splitting_fourform330_d1_320_theta4_lowering as lower8
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = ROOT/'results/direct_splitting_fourform330_d1_20261031'
SECOND = BASE/'coupled_vector_320_theta2_second_selected_exact_v1.json'
THIRD = BASE/'coupled_vector_320_theta2_third_old_theta8_selected_exact_v1.json'
FORWARD = BASE/'coupled_vector_320_theta2_third_full_forward_v1.json'
OUT = BASE/'coupled_vector_320_theta2_third_source_integer_bound_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = prior.gaussian(value)
    return abs(re)+abs(im)


def source_bound(records, branch, degree, max_spin):
    label = branch[:2] if branch.startswith('84') else branch
    exts = list(itertools.combinations(range(9), lower8.LENGTHS[label]))
    transformed = {ext: prior.vector_transport(ext, branch) for ext in exts}
    abstract = [item for row in records for item in row]
    assert abstract
    assert all(item[3] > 0 and item[3] & (item[3]-1) == 0
               for item in abstract)
    max_numerator = max(abs(item[2]) for item in abstract)
    max_denominator = max(item[3] for item in abstract)
    max_metric = max(abs(prior.inverse_form_metric(ext)[1]) for ext in exts)
    max_form_terms = max(len(x) for x in transformed.values())
    max_form_coefficient = max(norm(value)
                               for x in transformed.values() for value in x.values())
    bound = (len(abstract)*max_numerator*max_metric*max_form_terms*
             max_form_coefficient*max_spin**degree)
    assert bound < 2**53
    return {'abstract_records': len(abstract),
            'maximum_abstract_numerator': max_numerator,
            'maximum_dyadic_denominator': max_denominator,
            'source_L1_accumulation_bound': bound}


def main():
    assert not OUT.exists()
    second = json.loads(SECOND.read_text())
    third = json.loads(THIRD.read_text())
    forward = json.loads(FORWARD.read_text())
    assert second['passed'] and third['passed'] and forward['passed']
    phase = json.loads((ROOT/'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, _ = scalar.frame()
    spinor = prior.spinor_maps(g, c, phase, cd.charge_dual())
    max_spin = max(norm(complex(*coefficient))
                   for block in spinor for _, coefficient in block)
    with gzip.open(lower6.PAYLOAD, 'rt') as handle:
        payload6 = json.load(handle)['modules']
    receipt6 = json.loads(lower6.OUT.read_text())
    labels6 = json.loads(sextic.OUT.read_text())['source_channel_labels']
    cache8 = {}
    records = []
    bindings = [SECOND, THIRD, FORWARD, lower6.PAYLOAD, Path(__file__)]
    for j, _, _ in second['nonzero_old_fourform_theta6_terms']:
        branch, k, copy = labels6[j]
        label = branch[:2] if branch.startswith('84') else branch
        index = receipt6['modules'][label]['copy_labels'].index([k, copy])
        rows = [row[index] for row in payload6[label]]
        records.append({'source_degree': 6, 'label': [branch, k, copy],
                        **source_bound(rows, branch, 6, max_spin)})
    for _, k, branch, copy, _, _, _ in third['nonzero_old_theta8_correction_terms']:
        label = branch[:2] if branch.startswith('84') else branch
        stem = (f'coupled_third_old_theta8_transport_k{k}_{label}_v1'
                if k <= 1 else
                f'theta8_transport_k2_84_'+('0_4' if copy < 4 else '4_8'))
        if stem not in cache8:
            receipt_path = BASE/f'{stem}.json'
            receipt = json.loads(receipt_path.read_text())
            payload_path = ROOT/receipt['payload']
            assert receipt['passed'] and sha(payload_path) == receipt['payload_sha256']
            with gzip.open(payload_path, 'rt') as handle:
                payload = json.load(handle)['rows']
            cache8[stem] = (receipt, payload)
            bindings.extend((receipt_path, payload_path))
        receipt, payload = cache8[stem]
        index = receipt['copies'].index(copy)
        rows = [row[index] for row in payload]
        records.append({'source_degree': 8, 'label': [branch, k, copy],
                        **source_bound(rows, branch, 8, max_spin)})
    assert len(records) == 23
    max_bound = max(x['source_L1_accumulation_bound'] for x in records)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta2-third-source-integer-bound-v1',
        'passed': True,
        'source_terms': len(records),
        'maximum_physical_spinor_map_L1': max_spin,
        'maximum_source_L1_accumulation_bound': max_bound,
        'ieee754_exact_integer_limit': 2**53,
        'per_source': records,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in set(bindings)},
        'boundary': ('All 23 theta6/theta8 source assemblies use dyadic '
                     'abstract coefficients and have conservative per-key '
                     'bounds below the exact integer limit. The projected '
                     'target bound and cancellation are separate receipts.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'max_bound': max_bound,
                      'limit': 2**53}))


if __name__ == '__main__':
    main()
