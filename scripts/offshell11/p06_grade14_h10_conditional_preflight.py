#!/usr/bin/env python3
"""Conditional h10 source and h9 correction inventory after raw h8 rank."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from fractions import Fraction
from pathlib import Path

from p06_grade18_geometric_stream_rank import nullspace, rref

ROOT = Path(__file__).resolve().parents[2]
P06 = ROOT / 'docs/11d-offshell-work/P06'
H6 = P06 / 'actual-image-curvature-fourform-grade14-h6-three-row-necessary-reduction.json'
H8 = P06 / 'actual-image-curvature-fourform-grade14-h8-global-raw-rank3.json'
GEO = P06 / 'actual-image-curvature-fourform-grade14-h8-four-geometric-global-rank.json'
DUAL = P06 / 'actual-image-curvature-fourform-grade14-h8-q1-dual-target-probe.json'
PRE = P06 / 'actual-image-curvature-fourform-grade14-h8-preflight.json'
OUT = P06 / 'actual-image-curvature-fourform-grade14-h10-conditional-preflight.json'


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add(*weights):
    return tuple(sum(weight[index] for weight in weights) for index in range(4))


def target_count(degree: int) -> dict:
    vector = [(2, 0, 0, 0), (0, 2, 0, 0), (0, 0, 2, 0), (0, 0, 0, 2),
              (0, 0, 0, 0), (0, 0, 0, -2), (0, 0, -2, 0), (0, -2, 0, 0), (-2, 0, 0, 0)]
    spinor = [tuple(1 if ((i >> (3-j)) & 1) == 0 else -1 for j in range(4))
              for i in range(16)]
    shapes = {
        '44': [add(*(vector[i] for i in item)) for item in itertools.combinations_with_replacement(range(9), 2)],
        '84': [add(*(vector[i] for i in item)) for item in itertools.combinations(range(9), 3)],
        '128': [add(vector[i], spinor[j]) for i, j in itertools.product(range(9), range(16))],
    }
    target = (3, 3, 3, 1)
    radical = Counter(add(*(spinor[i] for i in item))
                      for item in itertools.combinations(range(16), degree))
    counts = []
    for left, right in (('44', '44'), ('44', '84'), ('84', '44'), ('84', '84'), ('128', '128')):
        pair = Counter(add(x, y) for x in shapes[left] for y in shapes[right])
        counts.append(sum(multiplicity * radical.get(tuple(target[j] - weight[j] for j in range(4)), 0)
                          for weight, multiplicity in pair.items()))
    return {'radical_words': sum(radical.values()), 'sector_counts': counts,
            'raw_target_weight_columns': sum(counts)}


def main() -> None:
    h6 = json.loads(H6.read_text())
    h8 = json.loads(H8.read_text())
    geo = json.loads(GEO.read_text())
    dual = json.loads(DUAL.read_text())
    pre = json.loads(PRE.read_text())
    assert all(value['passed'] for value in (h6, h8, geo, dual, pre))
    assert h8['complete_five_source_global_raw_target_rank'] == 3
    geom_rows = geo['selected_independent_rows']
    assert [(row['input'], row['output']) for row in geom_rows] == [(2452, 1641), (5737, 5739)]
    def qextra(inp: int, out: int) -> int:
        return next(row['values'][1] for row in dual['rows']
                    if row['input'] == inp and row['output'] == out)
    first = geom_rows[0]['values']
    second = geom_rows[1]['values']
    third = [2*value for value in first]
    assert third[:2] == [-713687040, 14868480]
    rows = [first + [qextra(2452, 1641)],
            second + [qextra(5737, 5739)],
            third + [qextra(54817, 26898)]]
    assert len(rref(rows, 5)[0]) == 3
    source_h8_kernel = nullspace(rows, 5)
    assert source_h8_kernel == [[7, -64, 352, 0, 0], [7, -54, 0, 13728, 0]]
    source = []
    for name, q, degree, previous_n in (("q2-theta18-00010", 2, 14, 6),
                                        ("q2-theta18-00010-copy1", 2, 14, 6),
                                        ("q2-theta18-10100", 2, 14, 6),
                                        ("q4-theta22-00010", 4, 10, 4),
                                        ("q6-theta26-00010", 6, 6, 2),
                                        ("q8-theta30-00010", 8, 2, 0)):
        n = previous_n + 2
        order = (q - 1 + n - degree//2)//2
        assert n + 2*order == 10
        source.append({'name': name, 'formal_degree': degree, 'radical_degree': n,
                       's_order': order, 'height': 10,
                       'filtered_exterior_choices_per_formal_mask': __import__('math').comb(degree, n)})
    branches = {}
    h8_indices = [0, 2, 4, 6, 8]
    h10_indices = [1, 9, 10, 3, 5, 7]
    for branch in ('plus', 'minus'):
        basis = h6['branches'][branch]['remaining_source_basis']
        assert len(basis) == 5 and all(len(vector) == 20 for vector in basis)
        restricted_rows = [[sum(rows[i][j]*basis[k][h8_indices[j]] for j in range(5))
                            for k in range(5)] for i in range(3)]
        residual_coefficients = nullspace(restricted_rows, 5)
        assert len(residual_coefficients) == 2
        residual_sources = [[sum(vector[k]*basis[k][coordinate] for k in range(5))
                             for coordinate in range(20)] for vector in residual_coefficients]
        h10_projection = [[source[coordinate] for coordinate in h10_indices]
                          for source in residual_sources]
        assert len(rref(h10_projection, 6)[0]) == 2
        branches[branch] = {'conditional_residual_dimension': 2,
                            'source_basis': residual_sources,
                            'h10_six_source_coordinate_projection': h10_projection,
                            'h10_projection_rank': 2}
    counts = {str(degree): target_count(degree) for degree in (1, 3, 5, 7, 9)}
    assert counts['9']['sector_counts'] == counts['7']['sector_counts']
    receipt = {'schema': 'p06-grade14-h10-conditional-preflight-v1', 'passed': True,
               'h8_raw_five_source_target_kernel': source_h8_kernel,
               'h10_source_blocks': source, 'branches': branches,
               'complete_regular_h9_correction': 'N9 + s*N7 + s²*N5 + s³*N3 + s⁴*N1',
               'ambient_raw_type768_weight_counts': counts,
               'input_sha256': {str(path.relative_to(ROOT)): sha(path)
                                for path in (H6, H8, GEO, DUAL, PRE)},
               'scope': 'Conditional h10 source/correction preflight only. The two-dimensional residual assumes that every selected h8 correction row is excluded; that audit remains open. No h10 target or selector verdict.'}
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + '\n')
    print(sha(OUT))


if __name__ == '__main__':
    main()
