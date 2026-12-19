#!/usr/bin/env python3
"""Exact degree-four scalar coevaluations for the first mixed-head lift."""

import collections
import gzip
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

import direct_splitting_coupled_vector_320_fk_degree2_84_survivor_grade4_scalar_basis_v1 as builder
import direct_splitting_coupled_vector_320_morita_source_scalar_n0_v1 as source0
import direct_splitting_coupled_vector_320_source_scalar_n1_v1 as lower
import p06_grade24_h3_type768_highest_gate as spin
from certify_hook429_k1_spinor_highest_v1 import metric2, permutation_sign
from certify_hook429_k2_even_highest_v1 import trace44


ROOT = Path(__file__).resolve().parents[2]
OLD = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
BASE = ROOT / 'results/direct_splitting_hook_parent_320_20261116'
HIGHEST = BASE / 'hook429_k4_even_highest_v1.json'
FIRST_LIFT = BASE / 'hook429_k3_k4_first_symbol_lift_v1.json'
RADICAL = OLD / 'coupled_vector_320_radical_highest_k4_v1.json'
PAYLOAD = BASE / 'hook429_k4_targeted_scalar_basis_v1.json.gz'
OUT = BASE / 'hook429_k4_targeted_scalar_basis_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lower_hook(vector, root):
    result = collections.defaultdict(int)
    for (h, b, c, kind, axes), value in vector.items():
        moved = lower.vector_lower(h, root) if h < 9 else None
        if moved is not None:
            result[(moved[0], b, c, kind, axes)] += value * moved[1]
        for pair, factor in lower.move_axes('form', (b, c), root):
            result[(h, *pair, kind, axes)] += value * factor
        if kind == '84':
            moved_axes = builder.exterior_lower(axes, root)
        else:
            assert kind == '44'
            moved_axes = []
            for position, axis in enumerate(axes):
                moved = lower.vector_lower(axis, root)
                if moved is not None:
                    new = axes[:position] + (moved[0],) + axes[position + 1:]
                    moved_axes.append((tuple(sorted(new)), moved[1]))
        for new, factor in moved_axes:
            result[(h, b, c, kind, new)] += value * factor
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


def audit(primitive):
    young = collections.defaultdict(int)
    trace = collections.defaultdict(int)
    physical_trace = collections.defaultdict(int)
    for (h, b, c, kind, axes, radical), coefficient in primitive.items():
        assert len(radical) == 4
        weight = tuple(source0.weight((h, b, c))[i] +
                       source0.weight(axes)[i] +
                       sum(spin.sw(r)[i] for r in radical)
                       for i in range(4))
        assert weight == (0, 0, 0, 0)
        if len({h, b, c}) == 3:
            young[(tuple(sorted((h, b, c))), kind, axes, radical)] += (
                coefficient * permutation_sign((h, b, c)))
        trace[(c, kind, axes, radical)] += coefficient * metric2(h, b)
        trace[(b, kind, axes, radical)] -= coefficient * metric2(h, c)
        if kind == '44':
            physical_trace[((h, b, c), radical)] += (
                coefficient * trace44(axes))
    assert not any(young.values())
    assert not any(trace.values())
    assert not any(physical_trace.values())
    for root in range(4):
        raised = collections.defaultdict(int)
        for (h, b, c, kind, axes, radical), coefficient in primitive.items():
            for (new_h,), factor in source0.external_roots(
                    'vector', (h,), root):
                raised[(new_h, b, c, kind, axes, radical)] += coefficient * factor
            for pair, factor in source0.external_roots(
                    'form', (b, c), root):
                raised[(h, *pair, kind, axes, radical)] += coefficient * factor
            for new, factor in source0.physical_roots(kind, axes, root):
                raised[(h, b, c, kind, new, radical)] += coefficient * factor
            for position, old in enumerate(radical):
                moved_r = spin.spin_raise(old, root)
                if moved_r is not None:
                    new = radical[:position] + (moved_r,) + radical[position + 1:]
                    sign = source0.sign(new)
                    if sign:
                        raised[(h, b, c, kind, axes, tuple(sorted(new)))] += (
                            coefficient * sign)
        assert not any(raised.values()), root


def main():
    highest = json.loads(HIGHEST.read_text())
    lift = json.loads(FIRST_LIFT.read_text())
    radical = json.loads(RADICAL.read_text())
    assert all(row['passed'] for row in (highest, lift, radical))
    selected = sorted(col - 25 for col, *_ in lift[
        'explicit_degree4_correction'] if col >= 25)
    assert selected == [5, 10, 12, 22, 24, 28]
    phase, _ = spin.phase_adapter(spin.read_gamma())
    modules = [builder.module(i, radical['irreps'][i], phase)
               for i in range(4)]
    records = []
    summary = []
    for local in selected:
        offsets = [0, 7, 14, 24, 29, 32]
        block = next(i for i in range(5) if offsets[i] <= local < offsets[i + 1])
        line = local - offsets[block]
        seed = {(tuple(raw_hook)[0], tuple(raw_hook)[1],
                 tuple(raw_hook)[2], kind, tuple(axes)): value
                for raw_hook, kind, axes, value in
                highest['blocks'][block]['basis'][line]}
        module, gram_inverse, gram, dependent, zero = modules[block]
        primitive, denominator, divisor = coevaluate(
            seed, module, gram_inverse)
        audit(primitive)
        output = [[list((h, b, c)), kind, list(axes), list(radical), value]
                  for (h, b, c, kind, axes, radical), value in
                  sorted(primitive.items())]
        records.append({'hook_k4_local_column': local,
                        'primitive_coefficients': output})
        summary.append({'hook_k4_local_column': local,
                        'radical_irrep_index': block,
                        'factor_highest_copy': line,
                        'radical_module_dimension': len(module),
                        'support': len(output),
                        'pairing_denominator': denominator,
                        'primitive_content': divisor,
                        'dependent_lowering_paths': dependent,
                        'zero_lowering_paths': zero,
                        'young_metric_physical_trace_and_raising_residuals': 0})
        print(f'k4 hook {local}: {len(output)} terms', flush=True)
    raw = json.dumps({'schema': 'hook429_k4_targeted_scalar_basis_payload_v1',
                      'lines': records}, separators=(',', ':'),
                     sort_keys=True).encode()
    PAYLOAD.write_bytes(gzip.compress(raw, mtime=0))
    report = {
        'schema': 'hook429_k4_targeted_scalar_basis_v1',
        'passed': True,
        'selected_hook_local_columns': selected,
        'lines': summary,
        'payload_path': str(PAYLOAD.relative_to(ROOT)),
        'payload_sha256': sha(PAYLOAD),
        'uncompressed_payload_sha256': hashlib.sha256(raw).hexdigest(),
        'uncompressed_payload_bytes': len(raw),
        'boundary': 'Six exact degree-four hook scalar lines used by the first displayed mixed-head symbol correction. Their contraction and wedge bands, regular lift, source membership and scalar image remain open.',
        'input_sha256': {str(path.relative_to(ROOT)): sha(path) for path in
                         (HIGHEST, FIRST_LIFT, RADICAL,
                          Path(builder.__file__), Path(lower.__file__),
                          Path(source0.__file__), Path(spin.__file__),
                          Path(metric2.__code__.co_filename).resolve(),
                          Path(trace44.__code__.co_filename).resolve(),
                          Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'output': str(OUT.relative_to(ROOT)),
                      'sha256': sha(OUT), 'payload_sha256': sha(PAYLOAD),
                      'supports': [row['support'] for row in summary]}))


if __name__ == '__main__':
    main()
