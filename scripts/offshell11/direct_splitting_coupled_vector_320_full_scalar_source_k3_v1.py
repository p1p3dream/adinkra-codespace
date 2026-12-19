#!/usr/bin/env python3
"""Construct all 19 invariant scalar source lines at radical degree three."""

import collections
import gzip
import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1 as builder

ROOT = builder.ROOT
BASE = builder.BASE
RADICAL = builder.RADICAL
SOURCE = builder.SOURCE
PAYLOAD = BASE / 'coupled_vector_320_full_scalar_source_k3_v1.json.gz'
OUT = BASE / 'coupled_vector_320_full_scalar_source_k3_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    highest_rad = json.loads(RADICAL.read_text())['irreps']
    highest_src = json.loads(SOURCE.read_text())['source']
    phase, _ = builder.spin.phase_adapter(builder.spin.read_gamma())
    modules = [builder.radical_module(i, highest_rad[i], phase)
               for i in range(2)]
    blocks = []
    summary = []
    for block in range(2):
        basis = highest_src[block]['basis']
        module, gram_inv, gram, dependent, zeros = modules[block]
        for line_index, line in enumerate(basis):
            seed = collections.defaultdict(int)
            for kind, axes, vector, spinor, value in line:
                seed[(kind, tuple(axes), vector, spinor)] += value
            seed = {key: value for key, value in seed.items() if value}
            primitive, denominator, common = builder.invariant_source(
                seed, module, gram_inv)
            bad_weight, raising = builder.audit_scalar(primitive)
            records = [[kind, list(axes), vector, spinor,
                        list(radical), value]
                       for (kind, axes, vector, spinor, radical), value
                       in sorted(primitive.items())]
            blocks.append({'radical_irrep_index': block,
                           'factor_line_index': line_index,
                           'weight_doubled': highest_rad[block]['highest_weight'],
                           'primitive_coefficients': records})
            summary.append({'radical_irrep_index': block,
                            'factor_line_index': line_index,
                            'radical_module_dimension': len(module),
                            'dependent_lowering_paths': dependent,
                            'zero_lowering_paths': zeros,
                            'gram_nonzero_cells': int(builder.np.count_nonzero(gram)),
                            'gram_inverse_nonzero_cells': sum(map(len, gram_inv)),
                            'invariant_pairing_denominator': denominator,
                            'primitive_gcd': common,
                            'scalar_support': len(records),
                            'weight_failures': bad_weight,
                            'raising_residuals': raising})
            print(f'block {block} line {line_index + 1}/{len(basis)} support {len(records)}', flush=True)
    assert len(blocks) == 19
    raw = json.dumps({'schema': 'coupled-vector-320-full-scalar-source-k3-payload-v1',
                      'blocks': blocks}, separators=(',', ':'), sort_keys=True).encode()
    PAYLOAD.write_bytes(gzip.compress(raw, mtime=0))
    report = {
        'schema': 'coupled-vector-320-full-scalar-source-k3-v1',
        'passed': True,
        'payload_path': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
        'uncompressed_payload_bytes': len(raw),
        'blocks': summary,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (RADICAL, SOURCE, Path(builder.__file__), Path(__file__))},
        'boundary': 'All nineteen invariant radical-degree-three scalar source lines in one-hot factor-highest normalization. This is not the full regular-DVR matrix, its integral lattice, or a physical irreducibility result.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'payload_sha256': sha(PAYLOAD),
                      'total_support': sum(x['scalar_support'] for x in summary)}))


if __name__ == '__main__':
    main()
