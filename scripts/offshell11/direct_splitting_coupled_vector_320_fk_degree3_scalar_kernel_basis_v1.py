#!/usr/bin/env python3
"""Invariant scalar basis for the two homogeneous radical-degree-three kernels."""

import collections
import gzip
import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1 as builder

ROOT = builder.ROOT
BASE = builder.BASE
RANKS = BASE / 'coupled_vector_320_fk_lowdegree_rank_audit_v2.json'
PAYLOAD = BASE / 'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json.gz'
OUT = BASE / 'coupled_vector_320_fk_degree3_scalar_kernel_basis_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    highest_rad = json.loads(builder.RADICAL.read_text())['irreps']
    highest_src = json.loads(builder.SOURCE.read_text())['source']
    ranks = json.loads(RANKS.read_text())['blocks']
    coefficients = [ranks[3]['primitive_kernel_basis'][0],
                    ranks[4]['primitive_kernel_basis'][0]]
    assert coefficients == [[0, 0, 1, 0, 0, 0, -1, 0, 0, 189, 0],
                            [0, 0, 2, 0, 0, 3, 0, 0]]
    phase, _ = builder.spin.phase_adapter(builder.spin.read_gamma())
    payload = []
    summary = []
    for block in range(2):
        seed = collections.defaultdict(int)
        for coefficient, line in zip(coefficients[block],
                                     highest_src[block]['basis']):
            for kind, axes, vector, spinor, value in line:
                seed[(kind, tuple(axes), vector, spinor)] += coefficient * value
        seed = {key: value for key, value in seed.items() if value}
        module, gram_inv, gram, dependent, zeros = builder.radical_module(
            block, highest_rad[block], phase)
        primitive, denominator, common = builder.invariant_source(
            seed, module, gram_inv)
        bad_weight, raising = builder.audit_scalar(primitive)
        records = [[kind, list(axes), vector, spinor, list(radical), value]
                   for (kind, axes, vector, spinor, radical), value
                   in sorted(primitive.items())]
        payload.append({'weight_doubled': highest_rad[block]['highest_weight'],
                        'primitive_coefficients': records})
        summary.append({'weight_doubled': highest_rad[block]['highest_weight'],
                        'highest_source_coefficients': coefficients[block],
                        'radical_module_dimension': len(module),
                        'dependent_lowering_paths': dependent,
                        'zero_lowering_paths': zeros,
                        'gram_nonzero_cells': int(builder.np.count_nonzero(gram)),
                        'gram_inverse_nonzero_cells': sum(len(x) for x in gram_inv),
                        'invariant_pairing_denominator': denominator,
                        'primitive_gcd': common,
                        'scalar_support': len(records),
                        'weight_failures': bad_weight,
                        'raising_residuals': raising})
    raw = json.dumps({'schema': 'coupled-vector-320-fk-degree3-scalar-kernel-basis-payload-v1',
                      'blocks': payload}, separators=(',', ':'), sort_keys=True).encode()
    PAYLOAD.write_bytes(gzip.compress(raw, mtime=0))
    report = {
        'schema': 'coupled-vector-320-fk-degree3-scalar-kernel-basis-v1',
        'passed': True,
        'payload_path': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
        'blocks': summary,
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (builder.RADICAL, builder.SOURCE, RANKS,
                          Path(builder.__file__), Path(__file__))},
        'boundary': 'Two explicit invariant radical-degree-three scalar homogeneous kernel vectors. Their active-factor highest coefficients are the exact saved null vectors; their radical-degree-four effects and a joint lift test are separate calculations.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'payload_sha256': sha(PAYLOAD),
                      'supports': [x['scalar_support'] for x in summary]}))


if __name__ == '__main__':
    main()
