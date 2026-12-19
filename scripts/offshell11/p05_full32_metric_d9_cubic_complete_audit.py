#!/usr/bin/env python3
"""Substitute the common frozen-42 witness and certify the exact cubic span."""
from argparse import ArgumentParser
from pathlib import Path
import json

import p05_full32_metric_d9_cubic_complete as C

J, X, V, T, S, W, D, Z = C.J, C.X, C.V, C.T, C.S, C.W, C.D, C.Z


def load(p):
    return json.loads(p.read_text())


def gauss(xs):
    return list(map(S.D.gaussian, xs))


def dot(xs, ys):
    return T.sumz(X.mul(a, b) for a, b in zip(xs, ys, strict=True))


def inverse_fit(A, cols, p):
    """Use the saved column order, and prefer the inherited rows when choosing pivots."""
    if not cols:
        raise ValueError("empty basis")
    rows = [list(r) for r in zip(*[A[j] for j in cols], strict=True)]
    order = p + [j for j in range(len(rows)) if j not in p]
    return [rows[i] for i in order], order


def check_basis(A, pivot_cols, p):
    rows, order = inverse_fit(A, pivot_cols, p)
    n = len(pivot_cols)
    basis = [list(col) for col in zip(*rows, strict=True)]
    cert = X.membership(basis, [Z]*len(rows))
    piv = [order[i] for i in cert["pivot_rows"]]
    relations = []
    for a in A:
        fit = X.membership([[c[i] for i in piv] for c in (A[j] for j in pivot_cols)],
                           [a[i] for i in piv])
        u = gauss(fit["exact_combination_on_pivot_rows"])
        assert a == [dot([A[j][i] for j in pivot_cols], u) for i in range(len(rows))]
        relations.append(fit["exact_combination_on_pivot_rows"])
    return dict(rank=n, basis_columns=pivot_cols, pivot_rows=piv,
                det=cert["det"], all_columns_in_basis=relations)


def main():
    parser = ArgumentParser(description=__doc__)
    for k in ("screen", "exact", "reduced", "output"):
        parser.add_argument(k, type=Path)
    parser.add_argument("--retry", type=Path)
    x = parser.parse_args()
    a, b, c = map(load, (x.screen, x.exact, x.reduced))
    assert b["screen"] == V.L.digest(x.screen)
    assert a["prior_screen"] == b["prior"] == C.SCREEN
    assert a["failed_witness"] == b["miss"] == c["miss"] == C.MISS
    assert a["fit"] == b["fit"] == c["fit"] == C.FIT
    words, Y, base, piv, Qr, fit, miss = C.data()
    assert a["disjoint_target"] == list(map(list, words))
    assert a["exact_source"] == [D.stringify(v) for v in Y]
    assert not any(r[0] != Z for r in base) and piv == [0, 4, 12, 18, 19, 23, 31]
    old = [list(v) for v in zip(*base, strict=True)]
    closed = {tuple(d["id"]): gauss(d["full"]) for d in b["exact_columns"]}
    assert len(closed) == len(b["exact_columns"])
    retry = {}
    if x.retry:
        retry = load(x.retry)
        assert retry["screen"] == b["screen"] and retry["retry_parent"] == V.L.digest(x.exact)
        assert retry["fit"] == C.FIT and retry["miss"] == C.MISS and not retry["blocked"]
        promoted = {tuple(d["id"]): gauss(d["full"]) for d in retry["exact_columns"]}
        assert set(promoted).isdisjoint(closed)
        assert set(promoted) == {tuple(d["id"]) for d in b["blocked"]}
        closed.update(promoted)
    assert len(c["full"]) == len(words) and not c.get("blocker")
    closed[(3,3,1,1,1,0,0)] = gauss(c["full"])
    expected = {(*d["highest_doubled"], *e) for d in a["todo"] for e in d["selected_ids"]}
    expected.add((3,3,3,3,3,0,0))
    previous = [tuple(d["id"]) for d in fit["columns"]]
    all_ids = set(previous) | expected
    assert len(expected) == 18 and len(all_ids) == 20 and set(closed) <= expected
    affinity = old + [closed[tuple(e)] for e in b["fit_columns"]]
    assert list(b["fit_columns"]) == [[9,3,1,1,1,0,0]]
    sol = gauss(b["shared_inclusion"]["exact_coefficients"])
    assert [dot(row, sol) for row in zip(*affinity, strict=True)] == Y
    cfit = check_basis(affinity, list(range(1, 9)), piv)
    assert cfit["pivot_rows"] == piv + [41]
    quotient = lambda q: [W.add(v, W.neg(dot(l, [q[i] for i in piv]))) for l,v in zip(Qr,q,strict=True)]
    assert all(quotient(v) == [Z]*42 for v in old)
    qY, qN = quotient(Y), quotient(affinity[-1])
    assert qY == [X.mul(sol[-1], v) for v in qN] and qN[41] != Z
    ids = previous + sorted(closed)
    cubic = old[-2:] + [closed[k] for k in sorted(closed)]
    projected = T.linear(list(map(list, zip(*cubic, strict=True))), [Z]*42, piv)
    cspan = check_basis(cubic, projected["pivot_columns"], piv)
    joined = old + cubic[2:]
    rank = T.linear(list(map(list, zip(*joined, strict=True))), [Z]*42, piv)
    jspan = check_basis(joined, rank["pivot_columns"], piv)
    q = [quotient(v) for v in cubic]
    qr = T.linear(list(map(list, zip(*q, strict=True))), [Z]*42, [])
    qspan = check_basis(q, qr["pivot_columns"], [])
    assert jspan["rank"] == 7 + qspan["rank"]
    d = D.S.D.R.DIR/"p05_full32_metric_d9_cubic_fit-20261203-audit.json"
    prev = load(d)
    added = sum(t["orbit_rows"] for t in [*miss["batches"][0]["covered"],miss["first_mismatch"]])
    has = prev["fixed_a_v_M_free_Theta_present_certified"] + added
    absent = prev["fixed_a_v_M_free_Theta_absent_structural"]
    undecided = prev["unresolved_nonforced_Theta_present"] - added
    assert (added, has, absent, undecided) == (360, 961908, 1821820, 131184)
    missing = sorted(all_ids-set(ids))
    result = dict(schema="p05-d9-cubic-frozen42-span-substitution-v1",
        parents={k: V.L.digest(getattr(x,k)) for k in ("screen","exact","reduced","retry")
                 if getattr(x,k)} |
                {"fit":C.FIT, "manifest_comparisons":C.MISS,"inherited_transport":V.L.digest(d)},
        exact_common_fit=cfit | {"all_42_residuals":[D.stringify(Z)]*42,
            "common_coefficients":b["shared_inclusion"]["exact_coefficients"],
            "augmented_rank":8, "gain_id":b["fit_columns"][0]},
        cubic_copy_ids=ids, cubic_42_columns=[[D.stringify(t) for t in v] for v in cubic],
        exact_read_count=len(ids), unread=missing, projected_cubic=cspan,
        projected_rank_upper=min(12,cspan["rank"]+len(missing)),
        joined_order="eight old columns, then the new cubic IDs in cubic_copy_ids[2:]",
        projected_joined=jspan, seven_pivot_quotient=qspan,
        exact_source_quotient=[D.stringify(v) for v in qY],
        exact_gain_quotient=[D.stringify(v) for v in qN],
        transport=dict(added_manifest_orbits=[0,1,2], added_literal_rows=added,
            theta_present_certified=has, theta_absent_structural=absent,
            total_certified=has+absent, theta_present_untested=undecided,
            theta_present_untested_orbits=788))
    x.output.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(dict(exact_read_count=len(ids), projected_cubic=cspan["rank"],
        projected_rank_upper=result["projected_rank_upper"], projected_joined=jspan["rank"],
        quotient=qspan["rank"], minor=cfit["det"], exact_quotient_pivot=D.stringify(qN[41]),
        unread=missing), indent=2))


if __name__ == "__main__":
    main()
