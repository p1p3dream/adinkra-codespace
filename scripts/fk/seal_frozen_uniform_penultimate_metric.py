#!/usr/bin/env python3
"""Exact trace lift and nonnull strict obstruction for the penultimate metric."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import reduce as fold
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from operator import xor
from pathlib import Path

from compile_high_frame_first_momentum_head import SIG, gamma_word, metric_rule, spinor_rule
from seal_corrected_77_vertex_parity import add, t_gamma
from seal_frozen_frame29_top_form import insert
from seal_frozen_uniform_strict_target_lift import exact_pivots, reduce
from stage_frozen_frame28_first_curl import cliff_wedge
from stage_frozen_frame28_top_rarita import ALL, scaled_add


def signed_pair(h, a):
    assert h != a
    return insert(a, ALL ^ (1 << a) ^ (1 << h))[1]


def anti(data):
    out = {}
    for (h, a, *slot), z in data.items():
        if h == a:
            add(out, (h, a, *slot), z)
        else:
            add(out, (min(h, a), max(h, a), *slot), signed_pair(h, a)*z*(1 if h < a else -1))
    return out


def insert_from_pair(h, a, slot):
    return {(h, a, *slot): signed_pair(h, a), (a, h, *slot): signed_pair(a, h)}


def invert_insertion(data):
    assert not anti(data)
    ret = {(h, a, *slot): signed_pair(h, a)*z
           for (h, a, *slot), z in data.items() if h < a}
    replay = {}
    for (h, a, *slot), z in ret.items():
        scaled_add(replay, insert_from_pair(h, a, slot), z)
    assert replay == data
    return ret


def encode(rows):
    return [[*k, Q(v).numerator, Q(v).denominator] for k, v in sorted(rows.items())]


def s(n):
    return comb(n+10, 10) if n >= 0 else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    r = args.results
    files = {
        "clifford": "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        "translation": "physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json",
        "nonnull_form": "physical-fk-frozen-origin-strict-typed-lift-20261120/optional-form-uniform-sealed.json",
        "H27": "physical-fk-frozen-origin-strict-typed-lift-20261120/no-scale-replay.json",
        "last_band": "physical-fk-frozen-uniform-socle-potentials-20261120/potential-graph-sealed.json",
    }
    raw = {k: (r / f).read_bytes() for k, f in files.items()}
    data = {k: json.loads(v) for k, v in raw.items()}
    cl, trans = data["clifford"], data["translation"]
    g, cinv = cl["gamma_columns"], cl["C_inverse_columns"]
    assert g == trans["gamma_columns"]
    assert data["nonnull_form"]["last_band_nonnull_anchor"]["wedge_row"] == "-1"
    assert data["H27"]["characteristic_zero_cokernel_dimension_upper_bound"] <= 1
    b = trans["translation_i_coefficients"]
    direct = {(a, h, axis): c*d*b[s1][s2][axis] for a, (s1, c) in enumerate(cinv)
              for h, (s2, d) in enumerate(cinv) for axis in range(11)}
    assert all(direct[a, h, 0] + direct[a, h, 1] == cl["D_bracket_imaginary_coefficients"][a][h]
               for a in range(32) for h in range(32))
    charge = {s0: (a, phase) for a, (s0, phase) in enumerate(cinv)}
    shifts = [col[0][0] for col in g]
    assert all(a ^ z == shifts[i] for i, col in enumerate(g) for a, (z, _) in enumerate(col))
    cshift, = {a ^ z for a, (z, _) in enumerate(cinv)}
    masks = [sum(1 << i for i in members) for members in combinations(range(11), 3)]
    form_tags = {m: fold(xor, (a for i, a in enumerate(shifts) if m >> i & 1), 0) for m in masks}

    def connection(axis, H):
        out = {}
        for (i, j), v in H.items():
            for mu, n in ((i, j),) if i == j else ((i, j), (j, i)):
                if axis != n:
                    for a in range(32):
                        t, z = gamma_word(g, (axis, n), a)
                        add(out, (a, mu, t), Q(v*z, 2))
        return out

    def forced_spinor(axis, H):
        return {(a, mu, t): -v*(-1)**(31-a) for (a, mu, t), v in connection(axis, H).items()}

    def form_target(v):
        by_h = defaultdict(dict)
        for (h, mu, t), x in v.items():
            add(by_h[h], (1 << mu, t), x)
        ans = {}
        for h, col in by_h.items():
            for (f, t), z in cliff_wedge(g, cliff_wedge(g, col)).items():
                a, phase = charge[t]
                add(ans, (h, a, f), Q(z*phase, 2))
        return ans

    def projection(out):
        rows = defaultdict(dict)
        for (h, a, m), v in out.items():
            s0, phase = cinv[a]
            add(rows[h], (m, s0), phase*v)
        return {(h, m, t): z for h, col in rows.items()
                for (m, t), z in t_gamma(g, t_gamma(g, col)).items()}

    # Compare ALL 66 raw connection components to the existing calibrated
    # covariant null-line checker before using separate coordinate axes.
    for i in range(11):
        for j in range(i, 11):
            original = spinor_rule({(0, ALL, i, j): 1}, {}, {}, cl)
            rhs = connection(0, {(i, j): 1})
            scaled_add(rhs, connection(1, {(i, j): 1}), 1)
            assert {(1, ALL, *k): v for k, v in rhs.items()} == original

    # Nonnull anchor p=e^0. The transverse A_1 is already fixed by the
    # uncurled form law. Every longitudinal A_1 column and spinor gradient
    # matching the diagonal H signature is included below.
    q = 0
    tau = shifts[q]
    cols = []
    for h, a in combinations(range(32), 2):
        for m in masks:
            if m & 1 and h ^ a ^ form_tags[m] == tau ^ cshift:
                cols.append(((h, a, m), projection(insert_from_pair(h, a, (m,)))))
    longitudinal_column_count = len(cols)
    for h in range(32):
        z = projection(form_target({(h, q, h): 1}))
        cols.append(((h,), {k: -v for k, v in z.items()}))
    assert all(k[0] ^ shifts[k[1].bit_length()-1] ^ k[2] == tau
               for _, col in cols for k in col)
    pivots = exact_pivots(cols)
    assert len(pivots) == 311
    transverse_replays = []
    for name, H in (
        ("trace", {(j, j): 1 for j in range(1, 11)}),
        ("traceless", {(1, 1): 1, (3, 3): -1}),
    ):
        form = form_target(forced_spinor(q, H))
        assert not anti({k: v for k, v in form.items() if not k[2] & 1})
        rhs = projection({k: v for k, v in form.items() if k[2] & 1})
        e, x = reduce(pivots, rhs)
        rem = dict(e)
        bank = dict(cols)
        for k, v in x.items():
            scaled_add(rem, bank[k], v)
        assert rem == rhs
        assert bool(e) == (name == "traceless")
        augmented = exact_pivots([*cols, (("donor",), rhs)])
        assert len(augmented) == len(pivots)+int(bool(e))
        transverse_replays.append({"type": name, "unmatched_rows": encode(e),
                                   "augmented_rank": len(augmented), "coefficients_used": len(x)})

    # Construct one polynomial trace representative simultaneously in all
    # eleven momentum coefficients, using a single raw spinor gradient.
    H = {(i, i): SIG[i] for i in range(11)}
    epsilon = {h: (-1)**h for h in range(32)}
    all_form, all_metric, all_spinor = {}, {}, {}
    for axis in range(11):
        v = forced_spinor(axis, H)
        for h, x in epsilon.items():
            add(v, (h, axis, h), x)
        full_reverse = dict(connection(axis, H))
        for (h, mu, t), z in v.items():
            add(full_reverse, (h, mu, t), (-1)**(31-h)*z)
        assert full_reverse == {(h, axis, h): (-1)**(31-h)*x for h, x in epsilon.items()}
        all_spinor[axis] = v
        all_form[axis] = invert_insertion(form_target(v))
        m = {((ALL ^ word).bit_length()-1, a, i, j): z
             for (_, word, a, i, j), z in metric_rule(
                 {}, {(1, ALL ^ (1 << h), mu, t): z for (h, mu, t), z in v.items()}, cl).items()}
        for a in range(32):
            for h in range(32):
                for (i, j), z in H.items():
                    add(m, (h, a, i, j), Q(direct[a, h, axis]*z, 2)*(-1)**(31-h))
        all_metric[axis] = m
    xi = {}
    for (h, a, i, j), z in anti(all_metric[0]).items():
        assert i == 0
        xi[h, a, j] = z / (2 if j == 0 else 1)
    all_h = {}
    for axis in range(11):
        expected = {(h, a, *sorted((axis, i))): (2 if i == axis else 1)*z
                    for (h, a, i), z in xi.items()}
        assert anti(all_metric[axis]) == expected
        remainder = dict(all_metric[axis])
        for (h, a, i, j), z in expected.items():
            add(remainder, (h, a, i, j), -z*(signed_pair(h, a) if h != a else 1))
        all_h[axis] = {k: -v for k, v in invert_insertion(remainder).items()}

    cases = []
    for n, *_, last in data["last_band"]["dimensions_by_uniform_nilpotence_order"]:
        cases.append([n, last, s(n-2), last+s(n-2)])
    assert [z[-1] for z in cases[:4]] == [583, 6316, 37422, 160456]
    trace = {str(i): {"A30": encode(all_form[i]), "h30": encode(all_h[i]), "v31": encode(all_spinor[i])}
             for i in range(11)}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    trace_raw = json.dumps(trace, separators=(",", ":"), sort_keys=True).encode()
    trace_gz = gzip.compress(trace_raw, mtime=0)
    args.output.with_name("polynomial-trace-corrections.json.gz").write_bytes(trace_gz)
    result = {
        "schema": "11d-frozen-uniform-penultimate-conformal-and-exact-potential-quotient-v1",
        "input_sha256": {k: sha256(v).hexdigest() for k, v in raw.items()},
        "timelike_anchor": {"axis": 0, "longitudinal_form_columns": longitudinal_column_count,
                            "spinor_gradient_columns": 32, "exact_projected_span_rank": len(pivots),
                            "transverse_controls": transverse_replays},
        "polynomial_trace_case": {"raw_gradients": list(epsilon.items()), "h_connection_controls": 66,
                                  "metric_antisymmetric_rows_in_actual_gauge": len(xi),
                                  "potential_coefficient_sha256": sha256(trace_raw).hexdigest(),
                                  "archive_sha256": sha256(trace_gz).hexdigest(),
                                  "terms_per_axis": [[i, len(all_h[i]), len(all_form[i]), len(all_spinor[i])]
                                                     for i in range(11)]},
        "uniform_dimensions_N_last_band_penultimate_total": cases,
        "scope": "Full strict curvature-flat target potential quotient under the three uncurled "
                 "laws on every uniform momentum jet. No generic source gauge arrow and no "
                 "nonuniform-jet claim.",
    }
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print("Timelike projected ranks 311 (trace) and 312 (traceless). Full polynomial trace replay passes.")


if __name__ == "__main__":
    main()
