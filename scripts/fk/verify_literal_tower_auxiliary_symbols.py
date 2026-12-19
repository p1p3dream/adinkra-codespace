#!/usr/bin/env python3
"""Exact Clifford-band requirements with the literal source form gauge tower."""

from fractions import Fraction
from itertools import combinations
from math import lcm, prod
from pathlib import Path
import argparse
import hashlib
import json

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/fk_eq40_20261031"
CL = R / "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json"
TOWER = R / "physical-dual-typed-first-local-gauge-20261119/frozen-gauge-tower-minimum.json"
EIG = (0, 7, 16, 27)
FORMS = [tuple(sum(1 << a for a in ss) for ss in combinations(range(11), k))
         for k in range(5)]
INDEX = [{m:j for j,m in enumerate(ms)} for ms in FORMS]


def mm(a, b):
    assert a.shape[1] * int(np.abs(a).max()) * int(np.abs(b).max()) < 2**62
    return a @ b


def spin_form_sector(gamma, tag):
    deltas = [g[0][0] for g in gamma]
    def spin(mask):
        s = tag
        for a in range(11):
            if mask >> a & 1:
                s ^= deltas[a]
        return s
    def operator(n, d):
        M = np.zeros((len(FORMS[d]), len(FORMS[n])), dtype=np.int64)
        for i, source in enumerate(FORMS[n]):
            for a in range(11):
                bit = 1 << a
                if bool(source & bit) == (d > n):
                    continue
                target = source ^ bit
                t, v = gamma[a][spin(source)]
                assert t == spin(target)
                sign = (-1)**((source & (bit-1)).bit_count())
                if d > n and a == 0:
                    sign = -sign
                M[INDEX[d][target],i] += sign*v
        return M
    return mm(operator(2,3), operator(3,2))


def wedge(n, axes):
    M = np.zeros((len(FORMS[n+1]), len(FORMS[n])), dtype=np.int64)
    for j, mask in enumerate(FORMS[n]):
        for a in axes:
            bit = 1 << a
            if not mask & bit:
                M[INDEX[n+1][mask | bit], j] = (-1)**((mask & (bit-1)).bit_count())
    return M


def add_row(basis, values, label):
    row = list(map(Fraction, values))
    for p, (vec, _, _) in sorted(basis.items()):
        if row[p]:
            d = row[p]
            row = [x-d*y for x,y in zip(row,vec,strict=True)]
    for p, a in enumerate(row):
        if a:
            basis[p] = ([x/a for x in row], label, tuple(values))
            return


def main():
    cl = json.loads(CL.read_text())
    expected = json.loads(TOWER.read_text())
    assert expected["universal_descendant_obstruction_on_factored_source"][
        "left_p_linear_nonzero_coefficient_records"] == 42240
    gamma = cl["gamma_columns"]
    for a, tab in enumerate(gamma):
        assert all(t == (s ^ tab[0][0]) and v in (-1,1) for s, (t,v) in enumerate(tab))
        if a == 1:
            assert tab[0][0] == gamma[0][0][0]  # exteriors e^0 and e^1 land in same XOR sector
    eigen_den = [prod(k-j for j in EIG if j != k) for k in EIG]
    L = lcm(*eigen_den)
    I = np.eye(len(FORMS[3]), dtype=np.int64)
    # Joint exterior curvature retained as 11 distinct momentum coefficients.
    exterior_gram = sum(mm(M.T,M) for a in range(11) for M in [wedge(3,(a,))])
    assert np.array_equal(exterior_gram, 8*I)
    dims = [0]*4
    samples = {"timelike":{}, "null":{}}
    density = {name:[0]*4 for name in samples}
    for tag in range(32):
        A = spin_form_sector(gamma,tag)
        P = []
        for eigen, den in zip(EIG,eigen_den,strict=True):
            N = I.copy()
            for other in EIG:
                if other != eigen:
                    N = mm(A-other*I,N)
            assert np.array_equal(mm(A,N), eigen*N)
            P.append(N*(L//den))
        assert np.array_equal(sum(P), L*I)
        for k, N in enumerate(P):
            norm_trace = int(np.trace(N))
            assert norm_trace % L == 0
            dims[k] += norm_trace//L
        for name, axes in (("timelike",(0,)), ("null",(0,1))):
            Ew, Eprev = wedge(3,axes), wedge(2,axes)
            blocks = np.stack([mm(mm(Ew,N),Eprev) for N in P],axis=2)
            assert not blocks.sum(axis=2).any()
            for j, value in enumerate(np.count_nonzero(blocks,axis=(0,1))):
                density[name][j] += int(value)
            if len(samples[name]) < 3:
                for row, col in np.argwhere(blocks.any(axis=2)):
                    add_row(samples[name],[int(x) for x in blocks[row,col]],
                            [tag, FORMS[4][row], FORMS[2][col]])
                    if len(samples[name]) == 3:
                        break
    assert dims == [3520,1408,320,32] and sum(dims) == 5280
    for n,B in samples.items():
        assert len(B) == 3 and all(density[n])
        assert all(not sum(vec) for vec, _, _ in B.values())
    return {
        "schema": "11d-literal-tower-forced-auxiliary-symbols-v1",
        "scope": "Regular free polynomial PBW source with literal two-stage ordinary form tower and descendant correction p wedge U. The four ranks count independent formal projected coefficients, not new free fields.",
        "momentum_stacked_wedge_gram": "8 I on each of 32 sectors of dimension 165",
        "Clifford_WT_eigenvalues_on_spinor_threeforms": EIG,
        "Clifford_band_dimensions_in_order": dims,
        "forced_nonprimitive_symbol_dimensions_in_order": dims[2:],
        "all_bands_forced_at_first_derivative_weight": True,
        "scaled_projector_common_denominator": L,
        "leading_B_gauge_curl_cross_band_rank": {k:len(v) for k,v in samples.items()},
        "cross_band_kernel_in_both_charts": [1,1,1,1],
        "scaled_cross_band_nonzero_entry_counts": density,
        "cross_band_independent_equations": {
            k:[{"xor_sector_output_form_input_form": label, "integer_coefficients": vals}
               for _, label, vals in v.values()] for k,v in samples.items()
        },
        "no_separate_Clifford_band_curl_is_invariant_for_literal_B_at_leading_grade": True,
        "input_sha256": {str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                         for p in (CL,TOWER)}
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    text = json.dumps(main(), indent=2, sort_keys=True) + "\n"
    if args.output:
        args.output.write_text(text)
    else:
        print(text, end="")
