#!/usr/bin/env python3
"""Complete degree-three hook scalar coevaluation with targeted-line replay."""

import gzip
import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1 as builder
import p06_grade24_h3_type768_highest_gate as spin
from certify_hook429_k3_targeted_scalar_basis_v1 import (
    BASE, GAMMA, HIGHEST, OLD, RADICAL, ROOT, audit, coevaluate)


TARGETED = BASE / 'hook429_k3_targeted_scalar_basis_v1.json'
PAYLOAD = BASE / 'hook429_k3_full_scalar_basis_v1.json.gz'
OUT = BASE / 'hook429_k3_full_scalar_basis_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    highest = json.loads(HIGHEST.read_text())
    radical = json.loads(RADICAL.read_text())
    gamma_data = json.loads(GAMMA.read_text())
    targeted = json.loads(TARGETED.read_text())
    assert all(row['passed'] for row in (highest, radical, gamma_data, targeted))
    targeted_path = ROOT / targeted['payload_path']
    assert sha(targeted_path) == targeted['payload_sha256']
    targeted_lines = {line['hook_k3_local_column']: line['primitive_coefficients']
                      for line in json.loads(gzip.decompress(
                          targeted_path.read_bytes()))['lines']}
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_data['nonzero_gamma_entries']:
        gamma[v][b][a] = value
    phase, _ = spin.phase_adapter(spin.read_gamma())
    modules = [builder.radical_module(i, radical['irreps'][i], phase)
               for i in range(2)]
    records = []
    summary = []
    for local in range(24):
        block = 0 if local < 14 else 1
        line = local if block == 0 else local - 14
        seed = {tuple(key): value for key, value in
                highest['blocks'][block]['basis'][line]}
        module, gram_inverse, gram, dependent, zero = modules[block]
        primitive, denominator, divisor = coevaluate(
            seed, module, gram_inverse)
        audit(primitive, gamma)
        output = [[list((h, b, c)), v, a, list(radical), value]
                  for (h, b, c, v, a, radical), value in
                  sorted(primitive.items())]
        if local in targeted_lines:
            assert output == targeted_lines[local]
        records.append({'hook_k3_local_column': local,
                        'primitive_coefficients': output})
        summary.append({'hook_k3_local_column': local,
                        'radical_irrep_index': block,
                        'factor_highest_copy': line,
                        'radical_module_dimension': len(module),
                        'support': len(output),
                        'pairing_denominator': denominator,
                        'primitive_content': divisor,
                        'dependent_lowering_paths': dependent,
                        'zero_lowering_paths': zero,
                        'young_trace_gamma_and_raising_residuals': 0})
        print(f'k3 hook {local}: {len(output)} terms', flush=True)
    raw = json.dumps({'schema': 'hook429_k3_full_scalar_basis_payload_v1',
                      'lines': records}, separators=(',', ':'),
                     sort_keys=True).encode()
    PAYLOAD.write_bytes(gzip.compress(raw, mtime=0))
    report = {
        'schema': 'hook429_k3_full_scalar_basis_v1',
        'passed': True,
        'basis_dimension': 24,
        'targeted_lines_replayed_byte_identically': len(targeted_lines),
        'lines': summary,
        'payload_path': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
        'uncompressed_payload_bytes': len(raw),
        'boundary': 'All 24 exact degree-three hook scalar lines with Young, metric-trace, gamma-trace and raising checks, plus nine targeted-line replays. Neighboring operator bands, regular lifts, source membership and image remain separate.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, RADICAL, GAMMA, TARGETED, targeted_path,
                          Path(builder.__file__), Path(spin.__file__),
                          Path(coevaluate.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'payload_sha256': sha(PAYLOAD),
                      'support_total': sum(line['support'] for line in summary)}))


if __name__ == '__main__':
    main()
