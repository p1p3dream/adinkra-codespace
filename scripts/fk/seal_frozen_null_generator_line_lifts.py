#!/usr/bin/env python3
"""Check the coefficient identities, grading, and inputs for null-line lifts."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import struct


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def metric_polarization_identity():
    """Treat each C Gamma index and spinor coordinate as an independent slot."""
    pairs = tuple(combinations(range(11), 2))
    for (a, b), (c, d) in product(pairs, repeat=2):
        lhs, rhs = Counter(), Counter()

        def term(out, u, v, g, s, z):
            out[(*sorted((u, v)), g, s)] += z

        for u, v, i, j, z in ((a,c,b,d,1),(b,c,a,d,-1),
                              (a,d,b,c,-1),(b,d,a,c,1)):
            term(lhs, u, v, i, j, z)
            term(lhs, u, v, j, i, z)
        for (i, j), (k, l) in (((a, b), (c, d)), ((c, d), (a, b))):
            for u, g, x in ((i,j,1),(j,i,-1)):
                for v, s, y in ((k,l,1),(l,k,-1)):
                    term(rhs, u, v, g, s, x*y)
        assert lhs == rhs, ((a, b), (c, d))
    return len(pairs)**2


def check(root, output):
    d = root / 'physical-dual-typed-first-local-gauge-20261119'
    m = root / 'physical-fk-pure-primitive-source-20261119'
    inputs = {
        'typed_lift': d / 'frozen-full-null-physical-lift-typed-20261119.json',
        'generated_right_module': d / 'frozen-physical-null-radical-extension.json',
        'ordinary_generators': d / 'frozen-null-ordinary-generators-20261119/sealed.json',
        'top_volume': d / 'frozen-null-top-volume-readout-20261119/sealed.json',
        'metric_zero_A3': m / 'reduced-null-physical-typed-H-induced-A3-v3.json',
        'plan': m / 'strict-A3-formal-plan.bin',
        'literal_source': Path('src/physical_fk_trace_compensated_full_source.rs'),
        'matter_from_A3': Path('src/physical_fk_trace_compensated_map.rs'),
    }
    hashes = {k: digest(v) for k, v in inputs.items()}
    load = lambda k: json.loads(inputs[k].read_text())
    lift, right, ordinary, top, metric = map(load, (
        'typed_lift', 'generated_right_module', 'ordinary_generators',
        'top_volume', 'metric_zero_A3'))
    assert right['input_sha256']['full_lift'] == hashes['typed_lift']
    assert right['physical_simple_right_active_module_dimension'] == 256
    assert lift['scale'] == 0 and lift['all_matter_source_metric_classes_zero']
    assert lift['metric_top_matches_physical']
    assert lift['A3_and_Rarita_top_outputs_exact_physical_classes']
    assert lift['A3_and_Rarita_lower_radical_outputs_pure_gauge']
    assert lift['input_sha256']['metric_top_zero_A3'] == hashes['metric_zero_A3']
    assert metric['independent_ordered_word_replay'] and not metric['values']
    assert ordinary['input_sha256']['top_volume'] == hashes['top_volume']
    assert top['global_exact_shell_top_volume_isomorphism_to_ordinary_Euler_curvature_module']
    assert top['PBW_exterior_degree'] == 32
    assert ordinary['minimum_possible_degrees_by_sector'] == {
        'Maxwell': 2, 'Rarita': 3, 'Einstein': 4}

    wire = inputs['plan'].read_bytes()
    assert wire[:8] == b'FKSTRA31' and hashes['plan'] == lift['input_sha256']['strict_plan']
    n, = struct.unpack_from('<i', wire, 8)
    assert len(wire) == 12 + 28*n
    kind_counts = Counter()
    a3_grades = {'H': set(), 'scale': set()}
    for _, kind, _, _, v, axis, mul in struct.iter_unpack('<7i', wire[12:]):
        assert mul
        if kind == 0:
            assert 0 <= v <= 10 and axis == 11
            a3_grades['H'].add(3)
        elif kind == 1:
            assert 0 <= v <= 10 and 0 <= axis <= 10
            a3_grades['H'].add(1 + 2)
        else:
            assert kind == 2 and v == axis == 11
            a3_grades['scale'].add(2)
        kind_counts[kind] += 1
    assert a3_grades == {'H': {3}, 'scale': {2}}
    # From the bound literal source: h is DH + scale, the frozen psi is
    # a constant projector applied to D A3, and the curls have orders 2/1/1.
    turns = ('Maxwell', 'Rarita', 'Einstein')
    relative = dict(zip(turns, (0, 1, 2), strict=True))
    increments = {
        'H': dict(zip(turns, (5, 6, 5), strict=True)),
        'scale': dict(zip(turns, (4, 5, 4), strict=True)),
    }
    packets = {}
    for generator, degree in ordinary['minimum_possible_degrees_by_sector'].items():
        s = 32 + 2*degree - relative[generator]
        y = int(generator == 'Rarita')
        row = {}
        for packet, target in (('matter', 'Maxwell'), ('metric', 'Einstein')):
            item = {}
            for source, shift in increments.items():
                w = s + relative[target] - shift[target]
                parity = y ^ (source == 'H')
                exponents = {r: (w-r)//2 for r in range(parity, 33, 2)}
                assert all(w == r+2*z and z >= 0 for r, z in exponents.items())
                if target == 'Maxwell':
                    assert w + shift['Rarita'] == s + 1
                    assert w + shift['Einstein'] == s != s + 2
                else:
                    assert w + shift['Maxwell'] == s + 2 != s
                    assert w + shift['Rarita'] == s + 3 != s + 1
                item[source] = dict(weight=w, parity=parity, null_line_exponents=exponents)
            row[packet] = item
        packets[generator] = dict(weight_of_Maxwell=s, packets=row)
    output.write_text(json.dumps(dict(
        schema='11d-frozen-null-line-generator-lift-v1',
        input_sha256=hashes,
        exact_metric_selector_polarization_index_pairs=metric_polarization_identity(),
        strict_A3_plan_kinds=kind_counts,
        literal_curvature_weight_increments=increments,
        source_packets=packets,
        scope=('Checks the identities, coefficient weights and authenticated fibre inputs '
               'in the null-line lift proof. Does not certify a multivariate lift '
               'or an off-shell gauge section.')), indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('results', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    check(a.results, a.output)
