#!/usr/bin/env python3
"""Exact degree-three scalar coevaluations for the active-null hook heads."""

import collections
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_fk_degree2_84_scalar_first_correction_basis_v1 as builder
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import p06_grade24_h3_type768_highest_gate as spin
from certify_hook429_k1_spinor_highest_v1 import metric2, permutation_sign


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
HIGHEST = BASE / 'hook429_k3_odd_highest_v1.json'
ACTIVE_HEADS = BASE / 'hook429_k3_parity_eligible_active_intersection_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k3_v1.json'
GAMMA = OLD / 'coupled_vector_320_abstract_spin9_gamma_v1.json'
PAYLOAD = BASE / 'hook429_k3_targeted_scalar_basis_v1.json.gz'
OUT = BASE / 'hook429_k3_targeted_scalar_basis_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_hook(vector, root):
    result = collections.defaultdict(int)
    for (h, b, c, v, a), value in vector.items():
        moved = lower.vector_lower(h, root) if h < 9 else None
        if moved is not None:
            result[(moved[0], b, c, v, a)] += value * moved[1]
        for pair, factor in lower.move_axes('form', (b, c), root):
            result[(h, *pair, v, a)] += value * factor
        moved = lower.vector_lower(v, root)
        if moved is not None:
            result[(h, b, c, moved[0], a)] += value * moved[1]
        moved_a = lower.spinor_lower(a, root)
        if moved_a is not None:
            result[(h, b, c, v, moved_a)] += value
    return {key: value for key, value in result.items() if value}


def coevaluate(seed, module, gram_inverse):
    sources = []
    for _, path in module:
        vector = seed
        for root in path:
            vector = lower_hook(vector, root)
        sources.append(vector)
    scalar = collections.defaultdict(Fraction)
    for i, source in enumerate(sources):
        for j, factor in gram_inverse[i].items():
            for source_key, source_value in source.items():
                for radical_key, radical_value in module[j][0].items():
                    scalar[(*source_key, radical_key)] += (
                        factor * source_value * radical_value)
    scalar = {key: value for key, value in scalar.items() if value}
    assert scalar
    denominator = math.lcm(*(value.denominator for value in scalar.values()))
    divisor = math.gcd(*(int(value * denominator) for value in scalar.values()))
    assert divisor > 0
    primitive = {key: int(value * denominator) // divisor
                 for key, value in scalar.items()}
    return primitive, denominator, divisor


def audit(primitive, gamma):
    young = collections.defaultdict(int)
    trace = collections.defaultdict(int)
    gamma_trace = collections.defaultdict(int)
    for (h, b, c, v, a, radical), coefficient in primitive.items():
        assert len(radical) == 3
        weight = tuple(source0.weight((h, b, c))[i] + spin.vw(v)[i] +
                       spin.sw(a)[i] + sum(spin.sw(r)[i] for r in radical)
                       for i in range(4))
        assert weight == (0, 0, 0, 0)
        if len({h, b, c}) == 3:
            young[(tuple(sorted((h, b, c))), v, a, radical)] += (
                coefficient * permutation_sign((h, b, c)))
        trace[(c, v, a, radical)] += coefficient * metric2(h, b)
        trace[(b, v, a, radical)] -= coefficient * metric2(h, c)
        for output in range(16):
            gamma_trace[(h, b, c, output, radical)] += (
                coefficient * gamma[v][output][a])
    assert not any(young.values())
    assert not any(trace.values())
    assert not any(gamma_trace.values())
    for root in range(4):
        raised = collections.defaultdict(int)
        for (h, b, c, v, a, radical), coefficient in primitive.items():
            for (new_h,), factor in source0.external_roots(
                    'vector', (h,), root):
                raised[(new_h, b, c, v, a, radical)] += coefficient * factor
            for pair, factor in source0.external_roots(
                    'form', (b, c), root):
                raised[(h, *pair, v, a, radical)] += coefficient * factor
            moved = spin.vector_raise(v, root)
            if moved:
                raised[(h, b, c, moved[0], a, radical)] += (
                    coefficient * moved[1])
            moved_a = spin.spin_raise(a, root)
            if moved_a is not None:
                raised[(h, b, c, v, moved_a, radical)] += coefficient
            for position, old in enumerate(radical):
                moved_r = spin.spin_raise(old, root)
                if moved_r is not None:
                    new = radical[:position] + (moved_r,) + radical[position + 1:]
                    sign = source0.sign(new)
                    if sign:
                        raised[(h, b, c, v, a, tuple(sorted(new)))] += (
                            coefficient * sign)
        assert not any(raised.values()), root


def main():
    highest = json.loads(HIGHEST.read_text())
    heads = json.loads(ACTIVE_HEADS.read_text())
    radical = json.loads(RADICAL.read_text())
    gamma_data = json.loads(GAMMA.read_text())
    assert all(row['passed'] for row in (highest, heads, radical, gamma_data))
    selected = sorted({index for head in heads[
        'old_projection_rank_five_primitive_active_null_sections']
        for index, real, imaginary in head['hook_k3_local_coefficients']})
    assert selected == [2, 4, 5, 8, 9, 10, 14, 18, 21]
    gamma = [[[0 for _ in range(16)] for _ in range(16)] for _ in range(9)]
    for v, a, b, value in gamma_data['nonzero_gamma_entries']:
        gamma[v][b][a] = value
    phase, _ = spin.phase_adapter(spin.read_gamma())
    modules = [builder.radical_module(i, radical['irreps'][i], phase)
               for i in range(2)]
    records = []
    summary = []
    for local in selected:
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
    raw = json.dumps({'schema': 'hook429_k3_targeted_scalar_basis_payload_v1',
                      'lines': records}, separators=(',', ':'),
                     sort_keys=True).encode()
    PAYLOAD.write_bytes(gzip.compress(raw, mtime=0))
    report = {
        'schema': 'hook429_k3_targeted_scalar_basis_v1',
        'passed': True,
        'selected_hook_local_columns': selected,
        'lines': summary,
        'payload_path': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
        'uncompressed_payload_bytes': len(raw),
        'boundary': 'Nine exact degree-three hook scalar lines required by the four active-null mixed heads, not all 24 degree-three hook lines. Their full projected wedge/contraction bands, regular lift, old source membership and scalar image remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, ACTIVE_HEADS, RADICAL, GAMMA,
                          Path(builder.__file__), Path(lower.__file__),
                          Path(source0.__file__), Path(spin.__file__),
                          Path(metric2.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'payload_sha256': sha(PAYLOAD),
                      'supports': [row['support'] for row in summary]}))


if __name__ == '__main__':
    main()
