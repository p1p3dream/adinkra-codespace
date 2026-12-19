#!/usr/bin/env python3
"""Exact full-module old-Euler cancellation for 1/9 BF with the 11+55 carrier."""
from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from sympy import Matrix

from seal_component_euler_action_signature import B, D, F, PAIRS, S, header, sha

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "offshell11"))
from count_p04_invariant_channels import convolve, exterior as exterior_character, invariant_dimension

GRADES = tuple(range(6))
ACTIVE = ((0, 4), (0, 1, 2, 4)) + ((0, 1, 2, 3, 4),)*4
NUMERATORS = {1: (-18, -3, -9, 9), 2: (-9, 9, -18, -9, -9)}
ROWS = [(26, 27, 84, 281), (20, 27, 56, 142), (6, 16, 247, 107), (1, 12, 47, 304),
        (14, 26, 166, 178), (1, 14, 172, 206), (10, 10, 130, 27), (14, 24, 112, 129),
        (0, 18, 202, 115), (23, 23, 284, 284), (2, 3, 291, 290)]


def seal(root, action):
    bound = json.loads(action.read_bytes())["inputs_sha256"]
    layout = json.loads((root/"docs/11d-offshell-work/P00/legacy-layouts.json").read_bytes())
    gm = layout["formats"]["H1760MJ1"]
    gp = root/gm["path"]
    jpath = root/"results/component_fermion_closure_euler_homotopy_v1/device.json.bin"
    qpath = root/"results/component_susy_gauge_polynomial_v1/device.json.bin"
    assert sha(gp) == gm["sha256"] and gp.stat().st_size == gm["expected_bytes"]
    assert sha(jpath) == bound["fermionic_homotopy"] and sha(qpath) == bound["six_FB_and_BF"]
    jo, _ = header(jpath, b"FERMEUH1", "<6I2Q")
    qo, _ = header(qpath, b"QGAUGEP1", "<4IQ")
    j9 = np.memmap(jpath, dtype="<i2", mode="r", offset=jo+2*D*F*F,
                   shape=(len(PAIRS), F, F))
    bf = np.memmap(qpath, dtype="<i4", mode="r", offset=qo, shape=(S, B, F))
    fb6 = np.memmap(qpath, dtype="<i4", mode="r", offset=qo+4*S*B*F, shape=(D, S, F, B))
    gamma = np.frombuffer(gp.read_bytes(), dtype="<i1", offset=8+2*1024*8, count=D*S*S)
    gamma = gamma.reshape(D, S, S).astype(np.int64)
    assert np.array_equal(fb6[0, :, S:2*S, D].T, -3*(gamma[0] @ gamma[1]))
    eta = [-1]+[1]*(D-1)
    g = (gamma*np.array(eta)[:, None, None]).astype(np.int8)
    spin = np.arange(S, dtype=np.int8)
    g_out = np.argmax(np.abs(g), axis=1)
    g_sign = g[np.arange(D)[:, None], g_out, spin]
    assert np.all(np.sum(np.abs(g), axis=1) == 1)
    exterior = [list(combinations(range(D), k)) for k in GRADES]

    ext = [exterior_character(k) for k in GRADES]
    v2 = convolve(ext[1], ext[1])
    sym_v = v2-ext[2]
    sym_s, alt_s = ext[1]+ext[2]+ext[5], ext[0]+ext[3]+ext[4]
    sym_f = convolve(sym_v, sym_s)+convolve(ext[2], alt_s)
    target_dimensions = [invariant_dimension(convolve(ext[k], sym_f)) for k in (1,2,5)]
    assert target_dimensions == [3,4,4]
    hom_dimensions = [[invariant_dimension(convolve(convolve(v2, ext[k]), q)) for q in ext]
                      for k in GRADES]
    assert [sum(row) for row in hom_dimensions] == [len(a) for a in ACTIVE]

    @lru_cache(None)
    def cliff(word):
        if len(set(word)) != len(word):
            return spin, np.zeros(S, dtype=np.int8)
        neg = sum(x > y for i, x in enumerate(word) for y in word[i+1:])
        out, signs = spin, np.full(S, (-1)**neg, dtype=np.int8)
        for i in reversed(sorted(word)):
            signs = signs*g_sign[i, out]
            out = g_out[i, out]
        return out, signs

    p = [tuple(map(np.stack, zip(*(cliff(w) for w in ws)))) for ws in exterior]

    def contract(i, word):
        if i not in word:
            return 0, ()
        j = word.index(i)
        return eta[i]*(-1)**j, word[:j]+word[j+1:]

    @lru_cache(None)
    def t(u, v, k):
        ws = exterior[k]
        dst = np.empty((len(ACTIVE[k]), len(ws), S), dtype=np.int8)
        signs = np.zeros_like(dst)
        for j, w in enumerate(ws):
            cu, ru = contract(u, w)
            cv, rv = contract(v, w)
            cvu, rvu = contract(v, ru)
            factors = [(eta[u]*int(u == v), w), (cv, (u,)+rv), (cu, (v,)+ru),
                       (cu*cvu, rvu), (1, (u,v)+w)]
            for f, m in enumerate(ACTIVE[k]):
                scale, word = factors[m]
                out, sign = cliff(word)
                dst[f, j] = out
                if scale:
                    signs[f, j] = (-1 if 0 in w else 1)*scale*sign
        return dst, signs

    # One isolated nonzero value for each displayed tensor structure, including
    # the volume-dual high Clifford grades. This checks independence upstairs,
    # before composing two returns into the possibly lower-rank target.
    independent_columns = 0
    for k in GRADES:
        w = tuple(range(1, k+1))
        slot = exterior[k].index(w)
        outside = k+1
        locations = {0: (outside, outside), 4: (outside, outside+1)}
        if k:
            locations.update({1: (outside, w[0]), 2: (w[0], outside)})
        if k >= 2:
            locations[3] = (w[0], w[1])
        for m, (u, v) in locations.items():
            _, values = t(u, v, k)
            support = np.flatnonzero(np.any(values[:, slot, :], axis=1))
            assert support.tolist() == [ACTIVE[k].index(m)]
            independent_columns += 1
    assert independent_columns == 26

    # Bind the symmetric and skew spinor-square grading in the same real chart.
    metric = -gamma[0]
    for k, (dst, signs) in enumerate(p):
        for r in range(len(exterior[k])):
            matrix = np.zeros((S, S), dtype=np.int64)
            matrix[dst[r], spin] = signs[r]
            pair = metric@matrix
            assert np.array_equal(pair.T, pair if k in (1,2,5) else -pair)

    def path(u, v, r, s, a, b, k):
        pp, ps = p[k]
        tp, ts = t(v, u, k)
        return ((tp[:, :, b] == s)*ts[:, :, b]) @ (((pp[:, a] == r)*ps[:, a]).astype(np.int32))

    def row(a, b, i, j, k):
        u, r = divmod(i, S)
        v, s = divmod(j, S)
        return (path(u,v,r,s,a,b,k)+path(u,v,r,s,b,a,k)
                +path(v,u,s,r,a,b,k)+path(v,u,s,r,b,a,k)).tolist()

    rhs = Matrix([int(j9[PAIRS.index((a, b)), i, j]) for a, b, i, j in ROWS])
    matrices = [Matrix([row(a,b,i,j,k) for a,b,i,j in ROWS]) for k in GRADES]
    complete = Matrix.hstack(*matrices)
    assert complete.rank() == sum(target_dimensions) == len(ROWS)
    exclusions = []
    for subset in ((0, 1), (0, 2)):
        design = Matrix.hstack(*(matrices[k] for k in subset))
        witness = next(v for v in design.T.nullspace() if (v.T*rhs)[0])
        # Integer left-annihilator with a literal nonzero target pairing.
        witness *= np.lcm.reduce([int(q.q) for q in witness])
        assert not any(witness.T*design)
        exclusions.append({"grades": subset, "design_rank": design.rank(),
                           "augmented_rank": design.row_join(rhs).rank(),
                           "left_annihilator": [int(x) for x in witness],
                           "target_pairing": int((witness.T*rhs)[0])})
    design = Matrix.hstack(matrices[1], matrices[2])
    weights = Matrix(NUMERATORS[1]+NUMERATORS[2])
    assert design.rank() == 9 and design*weights == 2*rhs
    # Once the positive full replay below identifies the target as an invariant,
    # these evaluations are injective on the complete 11-dimensional range.
    minimal_support = []
    grade_dims = [len(w) for w in exterior]
    for n in range(1, len(GRADES)+1):
        for subset in combinations(GRADES, n):
            if any(set(z["grades"]).issubset(subset) for z in minimal_support):
                continue
            tested = Matrix.hstack(*(matrices[k] for k in subset))
            r = tested.rank()
            if tested.row_join(rhs).rank() == r:
                solution, params = tested.gauss_jordan_solve(rhs)
                solution = solution.subs({p: 0 for p in params})
                assert tested*solution == rhs
                minimal_support.append({"grades": subset, "matrix_rank": r,
                                        "carrier_dimension": sum(grade_dims[k] for k in subset),
                                        "one_pre_Euler_solution_for_J9": [str(x) for x in solution]})
    assert min(z["carrier_dimension"] for z in minimal_support) == 66

    # Literal all-pair/full-field replay. Each contribution is a scatter of a
    # signed permutation outer product, with no full auxiliary matrix.
    x = spin[:, None]
    y = spin[None, :]
    ai, aj = np.array(PAIRS).T

    def scatter(u, v):
        out = np.zeros((S, S, S, S), dtype=np.int32)
        for k in (1, 2):
            pp, ps = p[k]
            tp, ts = t(v, u, k)
            for f, n in enumerate(NUMERATORS[k]):
                for w in range(len(exterior[k])):
                    out[x, y, pp[w, :, None], tp[f, w, None, :]] += (
                        (n*ps[w, :, None].astype(np.int32))*ts[f, w, None, :])
        return out

    assert 4*sum(len(exterior[k])*sum(abs(n) for n in NUMERATORS[k]) for k in (1,2)) < 2**31
    cells = 0
    sign_mutant = 0
    for u in range(D):
        for v in range(u, D):
            forward = scatter(u, v)
            reverse = forward if u == v else scatter(v, u)
            ux, vx = slice(S*u,S*(u+1)), slice(S*v,S*(v+1))
            gram = forward[ai,aj]+forward[aj,ai]+reverse[ai,aj].transpose(0,2,1)+reverse[aj,ai].transpose(0,2,1)
            assert np.array_equal(gram, 2*j9[:,ux,vx].astype(np.int32)), (u,v)
            cells += gram.size
            if u != v:
                assert np.array_equal(gram.transpose(0,2,1), 2*j9[:,vx,ux].astype(np.int32)), (v,u)
                cells += gram.size
            if (u,v)==(1,1):
                sign_mutant = int(np.count_nonzero(-gram-2*j9[:,ux,vx].astype(np.int32)))
    assert cells == len(PAIRS)*F*F and sign_mutant

    # A shared mixed defect still exists before any higher derivative terms.
    # Use actual old BF for a cross pair and look only at a chosen one-form input.
    oa = None
    a, b = 0, 16
    for k in (1, 2):
        pp, ps = p[k]
        for w, form in enumerate(exterior[k]):
            for v in range(D):
                res = (ps[w,b]*bf[a,:,S*v+pp[w,b]])+(ps[w,a]*bf[b,:,S*v+pp[w,a]])
                nz = np.flatnonzero(res)
                if nz.size:
                    oi = int(nz[0])
                    oa = {"charges":[a,b], "carrier_grade":k, "carrier_basis":form,
                          "input_vector":v, "output_old_boson":oi, "defect":int(res[oi])}
                    break
            if oa:
                break
        if oa:
            break
    assert oa
    return {"schema":"11d-1-9-BF-66-carrier-OO-compression-v1",
            "source_sha256":{"gamma":gm["sha256"],"J9":bound["fermionic_homotopy"],
                             "BF_FB6":bound["six_FB_and_BF"],"base_action_receipt":sha(action)},
            "carrier_dimensions":[11,55],"carrier_dimension":66,
            "new_quotient_even_odd":[2*(D-1)*66,0],
            "T_coefficient_numerators":NUMERATORS, "T_denominator_for_J9_over_54":108,
            "full_352_coordinate_pre_Euler_cells":cells,"sign_mutant_sample_cells":sign_mutant,
            "necessary_rows_charge_a_b_old_F_row_col":ROWS,
            "small_design_positive_rank":9,
            "complete_sample_design_by_grade": [[list(map(int, r)) for r in m.tolist()]
                                                 for m in matrices],
            "sample_J9_targets": [int(x) for x in rhs],
            "T_multiplicities_by_carrier_and_Clifford_grade": hom_dimensions,
            "independently_isolated_T_columns": independent_columns,
            "target_invariant_dimensions_by_charge_grade_1_2_5": target_dimensions,
            "complete_invariant_evaluation_rank": 11,
            "inclusion_minimal_grade_supports": minimal_support,
            "smaller_grade_support_exclusions":exclusions,
            "OA_failure_at_origin":oa,
            "scope":"old-fermion OO cancellation; no mixed/AA or full-closure claim"}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name in ("root","action","output"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    z=seal(args.root,args.action)
    with args.output.open("x") as out:
        json.dump(z,out,indent=2,sort_keys=True)
        out.write("\n")
    print(z["full_352_coordinate_pre_Euler_cells"],z["smaller_grade_support_exclusions"],z["OA_failure_at_origin"])
