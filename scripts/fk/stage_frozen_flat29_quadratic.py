#!/usr/bin/env python3
"""Stage the literal highest-anchor comparison for the PBW29 or PBW28 flat irrep."""

import argparse
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from math import gcd, prod
from pathlib import Path

import numpy as np

from classify_frozen_flat30_quadratic import old_order, ordered
from run_frozen_flat_top_leading import load, put, sh
from stage_frozen_Maxwell_anchor_relations import exact_actions, stage
from stage_frozen_Maxwell_B5_endpoint import POS, root_matrices
from stage_frozen_Maxwell_top_intertwiners import FULL, action_basis
from stage_frozen_Maxwell_weighted_rows import halves, stage_coords, sumw
from stage_frozen_flat30_quadratic import P


def donor_checks(cl, case, maximum, lower):
    _, d = root_matrices(cl)
    roots = dict(zip(POS, d, strict=True))
    _, rr = exact_actions(cl, [3, 1, 0, 2, 4])
    n = 0
    for j, (alpha, _, _) in enumerate(rr):
        ep = roots[alpha] if alpha in roots else roots[tuple(-a for a in alpha)][::-1]
        for side, (sp, vec, _) in enumerate(ep):
            for d in range(maximum+1):
                Z = {((P,)*d, tuple(I), tuple(spins)): z for I, spins, z in case}
                for _ in range((d+1 if j == 0 else 1) if side == 0 else lower[j]):
                    rows = defaultdict(int)
                    for (mom, form, spins), x in Z.items():
                        for k, v in enumerate(mom):
                            for a, z in vec[v].items():
                                rows[tuple(sorted((*mom[:k], a, *mom[k+1:]))), form, spins] += z*x
                        for k, v in enumerate(form):
                            for a, z in vec[v].items():
                                f = (*form[:k], a, *form[k+1:])
                                if len(set(f)) == 3:
                                    sign, f = ordered(f)
                                    rows[mom, f, spins] += sign*z*x
                        for k, v in enumerate(spins):
                            for a, z in sp[v].items():
                                t = (*spins[:k], a, *spins[k+1:])
                                if len(set(t)) == len(spins):
                                    sign, t = ordered(t)
                                    rows[mom, form, t] += sign*z*x
                    Z = {k: v for k, v in rows.items() if v}
                assert not Z, (alpha, side, d)
                n += 1
    return n


def target(cl, spin, V, forms, case):
    gram = V.T @ np.diag([-1]+[1]*10) @ V
    assert not gram.imag.any()
    C = np.zeros((32, 32), dtype=np.complex128)
    for j, (i, c) in enumerate(cl["C_inverse_columns"]):
        C[i, j] = -c
    D = spin.T @ C @ spin
    assert not D.imag.any() and np.array_equal(D.real, D.real.round())
    assert np.all(np.count_nonzero(D, axis=0) == 1)
    D = D.real.astype(np.int64)
    D //= gcd(*map(int, D[D != 0]))
    out = defaultdict(int)
    for form, spins, v in case:
        dual = tuple(int(np.flatnonzero(D[:, s])[0]) for s in spins)
        sort_sign, comp = ordered(dual)
        word = FULL ^ sum(1 << a for a in comp)
        weight = sort_sign * (-1)**(sum(comp)-len(comp)*(len(comp)-1)//2) * prod(
            int(D[a, s]) for a, s in zip(dual, spins, strict=True))*v
        for j, a in enumerate(form):
            f = form[:j]+form[j+1:]
            if P not in f and gram[P, a]:
                sg, F = ordered((P, *f))
                out[word, forms.index(F)] += sg*(-1 if 0 in F else 1)*(-1)**j*int(gram[P, a].real)*weight
    assert any(out.values())
    return {k: v for k, v in out.items() if v}


def run(fixture, classification, inventory, out, maximum, minimum):
    out.mkdir(parents=True, exist_ok=True)
    cl, ref, q = load(fixture), load(classification), load(inventory)
    g=ref["PBW_degree"]
    assert ref["fixture_sha256"] == sh(fixture) and g in (28,29)
    packet, = q["packets"]
    lam = tuple(packet["doubled_generator_highest_weight"])
    wt,dim=((5,5,5,1,1),128128) if g==29 else ((6,6,6,0,0),182182)
    assert lam==wt
    gen = old_order(lam)
    D, = [v for v in ref["decomposition"] if tuple(v["highest_weight"])==wt and v["strict_multiplicity"]]
    assert D['irrep_dimension']==dim and D['strict_multiplicity']==1
    high, = D["null_component_generators"]
    high = [(tuple(f), tuple(s), z) for f, s, z in high]
    exponents = [1+(lam[i]-lam[i+1])//2 for i in range(4)]+[1+lam[4]]
    count = donor_checks(cl, high, maximum, exponents)
    sw, vw, hw, _, sp, V, _ = action_basis(cl)
    assert tuple(vw[P]) == (0, 0, 0, -2, 0)
    pencil = halves(sw, 16)
    forms = tuple(combinations(range(11), 3))
    chart = tuple((a, b) for a, b in combinations_with_replacement(range(11), 2) if P not in (a, b))
    form_w = [sumw(vw, f) for f in forms]
    met_w = [sumw(vw, f) for f in chart]
    T = target(cl, sp, V, forms, high)
    rows = {}
    for r in range(g%2, 33, 2):
        h = min(r, 32-r)
        A = (stage_coords(pencil, form_w, r, (g+4-r)//2, gen)
             if r<=g+4 and gen[3]+r-(g+4)>=-h-2 else np.zeros((0, 2), dtype=np.uint32))
        M = (stage_coords(pencil, met_w, r, (g+2-r)//2, gen)
             if r<=g+2 and gen[3]+r-(g+2)>=-h else np.zeros((0, 2), dtype=np.uint32))
        if len(A):
            rows[f"A{r}"] = A
        if len(M):
            rows[f"Metric{r}"] = M
        if r == g:
            assert set(T) <= set(map(tuple, A.tolist()))
            rows[f"rhs_A{g}"] = np.array([[T.get(tuple(k), 0), 0] for k in A.tolist()], dtype=np.int64)
    container = out / "flat-top-layout.npz"
    np.savez_compressed(container, **rows, forms=np.asarray(forms, dtype=np.int16),
                        metric_chart_fields=np.asarray(chart, dtype=np.int16))
    _, roots = exact_actions(cl, [3, 1, 0, 2, 4])
    report = []
    for carrier in packet["carriers"]:
        scalar = carrier["field"] == "scale"
        for B in carrier["grades"]:
            d, r = B["momentum_degree"], B["exterior_degree"]
            if not minimum <= d <= maximum or not B["hom_dimension"]:
                continue
            name = f"scale{r}" if scalar else f"H{r}"
            keys = stage_coords(pencil, [(0,)*5] if scalar else hw, r, d, gen)
            assert len(keys) == B["open_pair_coordinates"]
            raw = out / (name+"-coordinates.bin")
            keys.astype("<u4").tofile(raw)
            info = stage(out / (name+".coo"), [tuple(map(int, k)) for k in keys],
                         np.zeros((len(keys), 0), dtype=np.int64), roots, d, scalar, False,
                         donor_lower_powers=exponents, signed_coo=out / (name+".signed-coo"))
            report.append(dict(name=name, momentum_degree=d, exterior_degree=r, scalar=scalar,
                               independent_Hom_dimension=B["hom_dimension"], source_coordinates_sha256=sh(raw), **info))
            print(name, info["rows"], info["columns"], B["hom_dimension"], flush=True)
    A = {k: len(v) for k, v in rows.items() if k.startswith("A")}
    M = {k: len(v) for k, v in rows.items() if k.startswith("Metric")}
    put(out / "layout.json", {
        "schema": f"11d-quadratic-pbw{g}-flat-anchor-v1", f"pbw{g}_quadratic": True,
        "cross_band_top_degree": 32-(g%2), "spinor": bool(g%2), "leading_only_layout": False,
        "highest_weight": lam, "donor_dimension": dim, "donor_highest_vector": high,
        "symbolic_donor_root_power_annihilators_checked": count, "donor_lower_powers": exponents,
        "maximum_source_momentum_degree": maximum, "minimum_source_momentum_degree": minimum,
        "source_anchor_width": sum(x["independent_Hom_dimension"] for x in report),
        "covariant_source_width": packet["total_intertwiners"], "clifford_sha256": sh(fixture),
        "classification_sha256": sh(classification), "inventory_sha256": sh(inventory),
        "layout_sha256": sh(container), "leading_source_anchor_cases": report, "target_row_sizes": {**A, **M},
        "A3_rows": sum(A.values()), "metric_rows": sum(M.values()), f"normalized_rhs_A{g}": list(T.values()),
    })


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for n in ("fixture", "classification", "inventory", "out"):
        p.add_argument(n, type=Path)
    p.add_argument("--maximum", type=int, default=1)
    p.add_argument("--minimum", type=int, default=0)
    run(**vars(p.parse_args()))
