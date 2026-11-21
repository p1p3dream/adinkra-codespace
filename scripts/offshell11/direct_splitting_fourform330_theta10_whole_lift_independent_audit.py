#!/usr/bin/env python3
"""Independent whole-650 p0 symbol and theta12-obstruction pullback audit."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / 'results/direct_splitting_fourform330_d1_20261031'
PRIMARY = BASE / 'theta10_whole_first_lift_rowspace.json'
PRE = BASE / 'theta10_lift_preflight.json'
P0 = BASE / 'theta10_full_symbol_rank.json'
COKERNEL = BASE / 'theta12_necessary_j012_cokernel.json'
CHARACTER = BASE / 'theta10_full_character_independent_audit.json'
OUT = BASE / 'theta10_whole_first_lift_rowspace_independent_audit.json'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def q(pair):
    return Fraction(pair[0], pair[1])


def insert(row, pivots):
    remaining = {i: value for i, value in row.items() if value}
    while remaining:
        lead = min(remaining)
        old = pivots.get(lead)
        if old is None:
            scale = remaining[lead]
            pivots[lead] = {i: value/scale for i, value in remaining.items()}
            return True
        scale = remaining[lead]
        for i, value in old.items():
            new = remaining.get(i, 0) - scale*value
            if new:
                remaining[i] = new
            else:
                remaining.pop(i, None)
    return False


def reduce(row, pivots):
    remaining = {i: value for i,value in row.items() if value}
    while remaining:
        lead = min(remaining)
        old = pivots.get(lead)
        if old is None:
            break
        scale = remaining[lead]
        for i, value in old.items():
            new = remaining.get(i, 0) - scale*value
            if new:
                remaining[i] = new
            else:
                remaining.pop(i, None)
    return remaining


def pair_path(j,typ):
    if j == 3 and typ == '128':
        return BASE / 'theta9_pair_j3_128.json'
    if 3 <= j <= 5:
        return BASE / f'theta9_pair_j{j}_{typ}_sector_v2.json'
    return BASE / f'theta9_target_pair_j{j}_{typ}_low.json'


def main():
    primary = json.loads(PRIMARY.read_text())
    pre = json.loads(PRE.read_text())
    p0 = json.loads(P0.read_text())
    cokernel = json.loads(COKERNEL.read_text())
    character = json.loads(CHARACTER.read_text())
    assert all(x['passed'] for x in (primary, pre, p0, cokernel, character))
    assert character['physical_source_total'] == 650
    paths = {str(path.relative_to(ROOT)): sha(path)
             for path in (PRIMARY, PRE, P0, COKERNEL, CHARACTER)}
    sources = []
    for k in range(11):
        for typ in ('36', '84', '126'):
            for branch in (('84p','84n') if typ == '84' else (typ,)):
                n = pre['theta10_source_by_radical_degree'][k][typ]
                sources.extend((k,typ,branch,copy) for copy in range(n))
    assert len(sources) == 650
    assert [list(item) for item in sources] == primary['source_labels'] == p0['source_labels']
    source_index = {item:i for i,item in enumerate(sources)}
    p0_rows = []
    p0_labels = []
    for j in range(10):
        for target in ('16','128'):
            path = pair_path(j,target)
            pair = json.loads(path.read_text())
            assert pair['passed']
            d = pair['paired_invariant_target_dimension']
            block = [[{},{}] for _ in range(d)]
            paths[str(path.relative_to(ROOT))] = sha(path)
            for k in (j,j+1):
                for typ in ('36','84','126'):
                    for branch in (('84p','84n') if typ == '84' else (typ,)):
                        n = pre['theta10_source_by_radical_degree'][k][typ]
                        if not n:
                            continue
                        path = BASE / f'theta10_adjoint_k{k}_{branch}_j{j}_{target}.json'
                        adj = json.loads(path.read_text())
                        assert adj['passed'] and adj['copies'] == list(range(n))
                        paths[str(path.relative_to(ROOT))] = sha(path)
                        for copy, values in enumerate(adj['projected_d0_values_rational_pairs']):
                            assert len(values) == d
                            col = source_index[k,typ,branch,copy]
                            for t,(real,imag) in enumerate(values):
                                x,y = q(real),q(imag)
                                if x:block[t][0][col] = x
                                if y:block[t][1][col] = y
            for t,pairrows in enumerate(block):
                for component,row in enumerate(pairrows):
                    p0_rows.append(row)
                    p0_labels.append([j,target,t,component])
    assert len(p0_rows) == 1320 and p0_labels == primary['target_row_labels'] == p0['target_row_labels']
    scalar = {}
    for k in range(3):
        for typ in ('36','84','126'):
            for branch in (('84p','84n') if typ == '84' else (typ,)):
                n = pre['theta10_source_by_radical_degree'][k][typ]
                if not n:
                    continue
                path = BASE / f'theta10_leading_scalar_j0_adjoint_k{k}_{branch}.json'
                adj = json.loads(path.read_text())
                assert adj['passed'] and adj['copies'] == list(range(n))
                paths[str(path.relative_to(ROOT))] = sha(path)
                for copy, values in enumerate(adj['scalar_coordinate_values_rational_pairs']):
                    assert len(values) == 1 and q(values[0][1]) == 0
                    value = q(values[0][0])
                    if value:scalar[source_index[k,typ,branch,copy]] = value
    assert sorted((i,str(v)) for i,v in scalar.items()) == [tuple(x) for x in primary['scalar_nonzero_columns']]
    momentum = {}
    for j in range(3):
        for target in ('16','128'):
            path = BASE / f'theta11_pair_j{j}_{target}.json'
            if not path.exists():
                assert (j,target) == (0,'16')
                continue
            pair = json.loads(path.read_text())
            assert pair['passed']
            d = pair['paired_invariant_target_dimension']
            paths[str(path.relative_to(ROOT))] = sha(path)
            for t in range(d):momentum[j,target,t] = {}
            for typ in ('36','84','126'):
                for branch in (('84p','84n') if typ == '84' else (typ,)):
                    n = pre['theta10_source_by_radical_degree'][j][typ]
                    if not n:
                        continue
                    path = BASE / f'theta10_momentum_pullback_k{j}_{branch}_j{j}_{target}.json'
                    data = json.loads(path.read_text())
                    assert data['passed'] and data['copies'] == list(range(n))
                    paths[str(path.relative_to(ROOT))] = sha(path)
                    for copy, values in enumerate(data['projected_momentum_values_rational_pairs']):
                        assert len(values) == d
                        col = source_index[j,typ,branch,copy]
                        for t,(real,imag) in enumerate(values):
                            assert q(imag) == 0
                            value = q(real)
                            if value:momentum[j,target,t][col] = value
    assert len(momentum) == 80
    obstructions = []
    fixed = {i:Fraction(n,d) for i,n,d in p0['scalar_normalized_kernel_witness']['support']}
    assert len(fixed) == 19
    scale = 4*23_950_080
    for basis, saved in zip(cokernel['basis'], primary['obstruction_rows']):
        row = {}
        for (j,target,t,component),coefficient in basis['support']:
            assert component == 're'
            factor = q(coefficient)
            for col,value in momentum[j,target,t].items():
                row[col] = row.get(col,0) + factor*value
        row = {i:value for i,value in row.items() if value}
        assert [row.get(i,0) for i in range(650)] == [q(pair) for pair in saved]
        response = sum(row.get(i,0)*fixed.get(i,0) for i in fixed)
        assert response*scale == q(basis['defect_response'])
        obstructions.append(row)
    pivots = {}
    for row in p0_rows:insert(row,pivots)
    p0_rank = len(pivots)
    reduced = [reduce(row,pivots) for row in obstructions]
    obs_pivots = dict(pivots)
    for row in obstructions:insert(row,obs_pivots)
    obs_rank = len(obs_pivots)
    scalar_residual = reduce(scalar, obs_pivots)
    assert not scalar_residual
    assert (p0_rank,obs_rank) == (597,598)
    assert (p0_rank,obs_rank,obs_rank+bool(scalar_residual)) == (
        primary['p0_symbol_rank'],primary['plus_three_obstruction_rank'],primary['plus_scalar_j0_rank'])
    # On the one-dimensional p0 quotient, at least one obstruction detects the scalar.
    assert any(reduced)
    assert sum(scalar.get(i,0)*fixed.get(i,0) for i in fixed) == 1
    report = {'schema':'direct-splitting-fourform330-theta10-whole-first-lift-rowspace-independent-audit-v1',
              'passed':True,'source_columns':650,'p0_real_rows':1320,
              'momentum_target_complex_coordinates':80,
              'momentum_source_columns':sum(pre['theta10_source_by_radical_degree'][k]['physical_total'] for k in range(3)),
              'cokernel_rows':3,'exact_rank_sequence':[p0_rank,obs_rank,obs_rank],
              'scalar_j0_in_selected_obstruction_plus_p0_rowspace':True,
              'fixed_19term_obstruction_responses_match_physical_scale':True,
              'scope':'Complete invariant p0 theta10 source space and selected necessary theta12 j0..2 obstruction pullback. Radical-zero scalar j0 cannot survive a regular first lift; other scalar coordinates, off-support lift conditions and higher-leading sources remain open.',
              'input_sha256':paths}
    OUT.write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print(sha(OUT))


if __name__=='__main__':main()
