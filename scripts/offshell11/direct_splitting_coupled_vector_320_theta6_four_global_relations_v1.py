#!/usr/bin/env python3
"""Full physical forward replay of the four smallest sampled kernel relations."""

import gzip
import hashlib
import itertools
import json
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import direct_splitting_coupled_vector_320_theta6_sample_kernel_v1 as sampled
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta6_lowering as lowering
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

BASE = sampled.BASE
OUT = BASE / 'coupled_vector_320_theta6_four_global_relations_v1.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def norm(value):
    re, im = old.gaussian(value)
    return abs(re) + abs(im)


def main():
    assert not OUT.exists()
    receipt = json.loads(sampled.OUT.read_text())
    assert receipt['passed'] and receipt['exact_independent_relations'] == 32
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
    actions = sextic.projected_actions(gamma, c, metric, dual_gamma)
    action_max = max(norm(z) for rows in actions.values()
                     for row in rows for _, _, z in row)
    rows = []
    for relation_index in range(4):
        relation = receipt['relations'][relation_index]
        assert all(j < 105 for j, _ in relation)
        source = defaultdict(complex)
        raw_source_records = 0
        for j, coefficient in relation:
            branch, k, copy = labels[j]
            label = branch[:2] if branch.startswith('84') else branch
            index = lower['modules'][label]['copy_labels'].index([k, copy])
            exts = list(itertools.combinations(range(9),
                                               lowering.transport.LENGTHS[label]))
            transformed = {ext: old.vector_transport(ext, branch) for ext in exts}
            column = old.source_column([row[index] for row in payload[label]],
                                       exts, transformed, spinor)
            raw_source_records += len(column)
            for key, value in column.items():
                source[key] += coefficient * value
        source = {key: value for key, value in source.items() if value}
        source_max = max(norm(value) for value in source.values())
        bound = 27 * 330 * source_max * action_max
        assert bound < 2**53, bound
        target = defaultdict(complex)
        action_records = 0
        for (ext, mask), value in source.items():
            remaining = mask
            while remaining:
                bit = remaining & -remaining
                beta = bit.bit_length()-1
                remaining ^= bit
                orientation = -1 if (mask & (bit-1)).bit_count() & 1 else 1
                output_mask = mask ^ bit
                for a, alpha, action in actions[ext][beta]:
                    target[(a, alpha, output_mask)] += value * orientation * action
                    action_records += 1
        nonzero = sum(bool(value) for value in target.values())
        assert nonzero == 0, (relation_index, nonzero)
        rows.append({
            'relation_index': relation_index,
            'relation_terms': len(relation),
            'raw_source_records': raw_source_records,
            'combined_source_records': len(source),
            'action_records': action_records,
            'visited_full_target_keys': len(target),
            'nonzero_full_target_keys': nonzero,
            'conservative_exact_integer_bound': bound,
        })
        print('verified', relation_index, rows[-1], flush=True)
    report = {
        'schema': 'direct-splitting-coupled-vector-320-theta6-four-global-relations-v1',
        'passed': True,
        'relations': rows,
        'exact_arithmetic_limit': 2**53,
        'bindings': {str(p.relative_to(ROOT)): sha(p) for p in
                     (sampled.OUT, lowering.PAYLOAD, sextic.OUT,
                      Path(__file__))},
        'boundary': ('Full physical target zero for four of the 32 sampled '
                     'relations, all involving old four-form columns only. '
                     'The remaining 28 relations and global joint rank '
                     'remain unproved. No C_sigma/Fhat or irreducibility '
                     'claim follows.'),
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print(json.dumps({'receipt': str(OUT.relative_to(ROOT)), 'sha256': sha(OUT),
                      'verified_relations': len(rows)}))


if __name__ == '__main__':
    main()
