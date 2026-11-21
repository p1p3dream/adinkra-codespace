#!/usr/bin/env python3
"""Shard all invariant degree-four scalar source lines by radical irrep."""

import collections
import gzip
import hashlib
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1 as builder

ROOT = builder.ROOT
BASE = builder.BASE
RADICAL = builder.RADICAL
SOURCE = builder.SOURCE
OUT = BASE / 'coupled_vector_320_full_scalar_source_k4_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_source_all(vector, root):
    result = collections.defaultdict(int)
    for (kind, axes, physical_kind, physical_axes), value in vector.items():
        for nxt, factor in builder.lower.move_axes(kind, axes, root):
            result[(kind, nxt, physical_kind, physical_axes)] += value * factor
        if physical_kind == '84':
            moved = builder.exterior_lower(physical_axes, root)
        else:
            assert physical_kind == '44'
            moved = []
            for pos, old in enumerate(physical_axes):
                step = builder.lower.vector_lower(old, root)
                if step is not None:
                    nxt = list(physical_axes)
                    nxt[pos] = step[0]
                    moved.append((tuple(sorted(nxt)), step[1]))
        for nxt, factor in moved:
            result[(kind, axes, physical_kind, nxt)] += value * factor
    return {key: value for key, value in result.items() if value}


def main():
    radical = json.loads(RADICAL.read_text())['irreps']
    source = json.loads(SOURCE.read_text())['source']
    assert len(radical) == len(source) == 5
    builder.lower_src = lower_source_all
    phase, _ = builder.spin.phase_adapter(builder.spin.read_gamma())
    summaries = []
    shards = []
    for block in range(5):
        accepted, gram_inv, gram, dependent, zeros = builder.module(
            block, radical[block], phase)
        records_by_line = []
        for line_index, line in enumerate(source[block]['basis']):
            seed = collections.defaultdict(int)
            for kind, axes, physical_kind, physical_axes, value in line:
                seed[(kind, tuple(axes), physical_kind,
                      tuple(physical_axes))] += value
            seed = {key: value for key, value in seed.items() if value}
            primitive, denominator, common = builder.invariant_source(
                seed, accepted, gram_inv)
            bad_weight, raising = builder.audit_scalar(primitive)
            records = [[kind, list(axes), physical_kind,
                        list(physical_axes), list(radical_axes), value]
                       for (kind, axes, physical_kind, physical_axes,
                            radical_axes), value in sorted(primitive.items())]
            records_by_line.append({'factor_line_index': line_index,
                                    'primitive_coefficients': records})
            summaries.append({'radical_irrep_index': block,
                              'factor_line_index': line_index,
                              'radical_module_dimension': len(accepted),
                              'dependent_lowering_paths': dependent,
                              'zero_lowering_paths': zeros,
                              'invariant_pairing_denominator': denominator,
                              'primitive_gcd': common,
                              'scalar_support': len(records),
                              'weight_failures': bad_weight,
                              'raising_residuals': raising})
            print(f'irrep {block} line {line_index + 1}/{len(source[block]["basis"])} support {len(records)}', flush=True)
        path = BASE / f'coupled_vector_320_full_scalar_source_k4_irrep{block}_v1.json.gz'
        raw = json.dumps({'schema': 'coupled-vector-320-full-scalar-source-k4-shard-v1',
                          'radical_irrep_index': block,
                          'lines': records_by_line},
                         separators=(',', ':'), sort_keys=True).encode()
        path.write_bytes(gzip.compress(raw, mtime=0))
        shards.append({'radical_irrep_index': block,
                       'payload_path': str(path.relative_to(ROOT)),
                       'payload_sha256': sha(path),
                       'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
                       'uncompressed_payload_bytes': len(raw)})
        print(f'irrep {block} shard sealed', flush=True)
    assert len(summaries) == 25
    report = {
        'schema': 'coupled-vector-320-full-scalar-source-k4-v1',
        'passed': True, 'source_lines': 25,
        'shards': shards, 'blocks': summaries,
        'input_sha256': {str(p.relative_to(ROOT)): sha(p) for p in
                         (RADICAL, SOURCE, Path(builder.__file__), Path(__file__))},
        'boundary': 'All 25 degree-four invariant scalar source lines, sharded by radical irrep and checked for Spin9 invariance. No operator bands, common integral lattice, Fhat readout, or irreducibility claim.',
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT),
                      'total_support': sum(x['scalar_support'] for x in summaries)}))


if __name__ == '__main__':
    main()
