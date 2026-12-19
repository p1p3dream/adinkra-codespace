#!/usr/bin/env python3
"""Full physical replay of nine vector-coupled theta6 source relations."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta6_sample_kernel_v1 as sampled
import direct_splitting_coupled_vector_320_theta6_highest_v1 as vector_highest
import direct_splitting_coupled_vector_320_theta4_separator_v2 as vector
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = sampled.BASE
OUT = BASE / 'coupled_vector_320_theta6_coupled9_global_relations_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = old.gaussian(value)
    return abs(re) + abs(im)


def vector_sources(modules, spinor):
    seeds = []
    for k in range(1, 6):
        for seed in modules[str(k)]['vector9']['basis']:
            seeds.append({(tuple(rad), tuple(act)): Fraction(value)
                          for rad, act, value in seed})
    assert len(seeds) == 10
    records, dependent = vector.descend_vector(seeds)
    transformed = {(i,): {2+axis: coefficient
                          for axis, coefficient in adapter.vector_numerators(i)}
                   for i in range(9)}
    sources = [old.source_column([row[j] for row in records],
                                 [(i,) for i in range(9)], transformed, spinor)
               for j in range(10)]
    for seed in modules['3']['scalar']['basis']:
        one = [[[rad, act, value, 1] for rad, act, value in seed]]
        for leg in (0, 1):
            sources.append(old.source_column(one, [()], {(): {leg: 1}}, spinor))
    assert len(sources) == 14
    return sources, dependent


def add_source(target, source, coefficient):
    for key, value in source.items():
        target[key] += coefficient * value


def forward(source, actions, out):
    count = 0
    for (ext, mask), value in source.items():
        remaining = mask
        while remaining:
            bit = remaining & -remaining
            beta = bit.bit_length()-1
            remaining ^= bit
            orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
            target_mask = mask ^ bit
            for a, alpha, action in actions[ext][beta]:
                out[(a, alpha, target_mask)] += value * orientation * action
                count += 1
    return count


def main():
    assert not OUT.exists()
    sampled_receipt = json.loads(sampled.OUT.read_text())
    highest = json.loads(vector_highest.OUT.read_text())
    assert sampled_receipt['passed'] and highest['passed']
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    lower = json.loads(lowering.OUT.read_text())
    labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    form_actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    vector_actions = {}
    for ext in range(11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        vector_actions[ext] = [[(a, alpha, complex(projected[a][alpha, beta]))
                                for a in range(11) for alpha in range(32)
                                if projected[a][alpha, beta]] for beta in range(32)]
    max_form_action = max(norm(z) for rows in form_actions.values()
                          for row in rows for _, _, z in row)
    max_vector_action = max(norm(z) for rows in vector_actions.values()
                            for row in rows for _, _, z in row)
    new_sources, dependent = vector_sources(highest['modules'], spinor)
    rows = []
    for relation_index in range(23, 32):
        relation = sampled_receipt['relations'][relation_index]
        form_source = defaultdict(complex)
        vector_source = defaultdict(complex)
        raw_form_records = 0
        for j, coefficient in relation:
            if j >= 105:
                add_source(vector_source, new_sources[j-105], coefficient)
                continue
            branch, k, copy = labels[j]
            label = branch[:2] if branch.startswith('84') else branch
            index = lower['modules'][label]['copy_labels'].index([k, copy])
            exts = list(itertools.combinations(range(9),
                                               lowering.transport.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            column = old.source_column([row[index] for row in payload[label]],
                                       exts, transformed, spinor)
            raw_form_records += len(column)
            add_source(form_source, column, coefficient)
        form_source = {key: value for key, value in form_source.items() if value}
        vector_source = {key: value for key, value in vector_source.items() if value}
        form_bound = (27 * 330 * max((norm(x) for x in form_source.values()), default=0)
                      * max_form_action)
        vector_bound = (27 * 11 * max((norm(x) for x in vector_source.values()), default=0)
                        * max_vector_action)
        assert form_bound + vector_bound < 2**53
        out = defaultdict(complex)
        old_records = forward(form_source, form_actions, out)
        new_records = forward(vector_source, vector_actions, out)
        nonzero = sum(bool(value) for value in out.values())
        assert nonzero == 0, (relation_index, nonzero)
        rows.append({
            'relation_index': relation_index,
            'relation_terms': len(relation),
            'raw_old_source_records': raw_form_records,
            'combined_old_source_records': len(form_source),
            'combined_vector_source_records': len(vector_source),
            'old_forward_records': old_records,
            'vector_forward_records': new_records,
            'visited_full_target_keys': len(out),
            'nonzero_full_target_keys': nonzero,
            'conservative_exact_integer_bound': form_bound + vector_bound,
        })
        print('verified', relation_index, rows[-1], flush=True)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-coupled9-global-relations-v1',
        'passed': True,
        'relations': rows,
        'vector_lowering_dependent_paths_checked': dependent,
        'exact_arithmetic_limit': 2**53,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (sampled.OUT, vector_highest.OUT, lowering.PAYLOAD,
                      sextic.OUT, Path(__file__))},
        'boundary': ('Full physical target zero for the nine vector-coupled '
                     'sampled relations. Together with the 23 old-only '
                     'global relations and the sampled rank-87 minor this '
                     'can certify exact joint rank 87 in the specified '
                     'invariant theta6-to-theta5 map. It does not establish '
                     'a later lift, C_sigma, Fhat or off-shell closure.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'verified_relations': len(rows)}))


if __name__ == '__main__':
    main()
