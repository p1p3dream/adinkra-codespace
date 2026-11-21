#!/usr/bin/env python3
"""Exact 88-by-119 invariant target matrix for the coupled theta6 map."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta5_target_pivots_v1 as target
import direct_splitting_coupled_vector_320_theta6_coupled9_global_relations_v1 as coupled
import direct_splitting_coupled_vector_320_theta6_exact_rank_v1 as rank_proof
import direct_splitting_fourform330_d1_320_theta11_residual_probe as probe
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = target.BASE
OUT = BASE / 'coupled_vector_320_theta6_target_matrix_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def put(query, key, rowid, value):
    if value == (0, 0):
        return
    row = query.setdefault(key, {})
    new = add(row.get(rowid, (0, 0)), value)
    if new == (0, 0):
        row.pop(rowid, None)
    else:
        row[rowid] = new


def evaluate(source, query):
    values = [(0, 0) for _ in range(88)]
    hits = 0
    for key, value in source.items():
        pair = old.gaussian(value)
        for rowid, coefficient in query.get(key, {}).items():
            values[rowid] = add(values[rowid], mul(pair, coefficient))
            hits += 1
    return values, hits


def main():
    assert not OUT.exists()
    frame = json.loads(target.OUT.read_text())
    theorem = json.loads(rank_proof.OUT.read_text())
    assert frame['passed'] and theorem['passed']
    rows = frame['paired_physical_rows']
    assert len(rows) == 88
    forms = list(itertools.combinations(range(11), 4))
    binary_table, inverse_form = probe.action_tables()
    assert len(forms) == 330
    g, c, h = scalar.frame()
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual_gamma = [c @ x @ (-c) for x in gamma]
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    for form_id, ext in enumerate(forms):
        for beta in range(32):
            want = [(a, alpha, old.gaussian(value))
                    for a, alpha, value in actions[ext][beta]]
            got = [(a, alpha, (re, im))
                   for a, alpha, re, im in binary_table[form_id, beta]
                   if re or im]
            assert want == got, (form_id, beta)
    vector_inverse = defaultdict(list)
    for ext in range(11):
        raw = [np.zeros((32, 32), dtype=complex) for _ in range(11)]
        raw[ext] = c.astype(complex)
        projected, _ = jet.project(raw, dual_gamma, metric)
        for beta in range(32):
            for a in range(11):
                for alpha in range(32):
                    value = projected[a][alpha, beta]
                    if value:
                        vector_inverse[a, alpha, beta].append((ext, old.gaussian(value)))
    query_form = {}
    query_vector = {}
    for rowid, item in enumerate(rows):
        mask = item['physical_mask']
        for flat, wr, wi in item['covector']:
            a, alpha = divmod(flat, 32)
            for beta in range(32):
                bit = 1 << beta
                if mask & bit:
                    continue
                source_mask = mask | bit
                orientation = -1 if (source_mask & (bit-1)).bit_count() & 1 else 1
                for form_id, re, im in inverse_form[a, alpha, beta]:
                    z = mul((wr, wi), (re, im))
                    put(query_form, (forms[form_id], source_mask), rowid,
                        (orientation*z[0], orientation*z[1]))
                for ext, pair in vector_inverse[a, alpha, beta]:
                    z = mul((wr, wi), pair)
                    put(query_vector, (ext, source_mask), rowid,
                        (orientation*z[0], orientation*z[1]))
    print('queries', len(query_form), len(query_vector), flush=True)
    with gzip.open(lowering.PAYLOAD, 'rt') as handle:
        payload = json.load(handle)['modules']
    lower = json.loads(lowering.OUT.read_text())
    old_labels = json.loads(sextic.OUT.read_text())['source_channel_labels']
    phase = json.loads((ROOT / 'docs/11d-offshell-work/P06/'
                        'actual-image-curvature-fourform-grade24-h3-type768-highest.json').read_text())[
                        'abstract_spinor_phase_from_physical']
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    columns = []
    hit_counts = []
    for j, (branch, k, copy) in enumerate(old_labels):
        label = branch[:2] if branch.startswith('84') else branch
        index = lower['modules'][label]['copy_labels'].index([k, copy])
        exts = list(itertools.combinations(range(9),
                                           lowering.transport.LENGTHS[label]))
        transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
        source = old.source_column([row[index] for row in payload[label]],
                                   exts, transformed, spinor)
        values, hits = evaluate(source, query_form)
        columns.append(values)
        hit_counts.append(hits)
        if (j+1) % 10 == 0:
            print('old', j+1, 'hits', hits, flush=True)
    highest = json.loads(coupled.vector_highest.OUT.read_text())
    new_sources, dependent = coupled.vector_sources(highest['modules'], spinor)
    for j, source in enumerate(new_sources):
        values, hits = evaluate(source, query_vector)
        columns.append(values)
        hit_counts.append(hits)
        print('vector', j, 'hits', hits, flush=True)
    assert len(columns) == 119
    column_maps = [{rowid: pair for rowid, pair in enumerate(column)
                    if pair != (0, 0)} for column in columns]
    ranks = {str(p): sextic.rank_with_pivots(column_maps, p)[0]
             for p in (65521, 65537)}
    assert ranks == {'65521': 87, '65537': 87}, ranks
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-target-matrix-v1',
        'passed': True,
        'target_coordinate_rows': 88,
        'source_columns': 119,
        'matrix_columns': [[[re, im] for re, im in column] for column in columns],
        'two_prime_real_imaginary_ranks': ranks,
        'old_query_keys': len(query_form),
        'vector_query_keys': len(query_vector),
        'source_query_hits': hit_counts,
        'old_projected_action_binary_all_cells_match_direct': True,
        'vector_lowering_dependent_paths_checked': dependent,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (target.OUT, rank_proof.OUT, probe.ACTIONS,
                      lowering.PAYLOAD, coupled.vector_highest.OUT,
                      Path(__file__))},
        'boundary': ('Complete invariant target coordinate matrix and '
                     'rank check. A primitive intrinsic cokernel covector '
                     'and its action on other defects remain separate.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'ranks': ranks, 'old_hits': sum(hit_counts[:105]),
                      'vector_hits': sum(hit_counts[105:])}))


if __name__ == '__main__':
    main()
