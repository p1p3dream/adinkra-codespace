#!/usr/bin/env python3
"""Solve the strict derivative relation on the uniform first-order target lift."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from compile_high_frame_first_momentum_head import metric_rule
from seal_corrected_77_vertex_parity import add, t_gamma, w_metric
from seal_frozen_frame29_top_form import insert
from seal_frozen_uniform_curled_image import flux_columns, target_witness
from stage_frozen_frame28_top_rarita import ALL, scaled_add


def trace2(g, m, s):
    return t_gamma(g, t_gamma(g, {(m, s): 1}))


def exact_pivots(columns):
    basis = {}
    for label, col in columns:
        v = {k: Q(x) for k, x in col.items()}
        packet = {label: Q(1)}
        while v:
            i = min(v)
            c = v[i]
            if i in basis:
                old, old_packet = basis[i]
                scaled_add(v, old, -c)
                scaled_add(packet, old_packet, -c)
                continue
            v = {k: n / c for k, n in v.items()}
            packet = {k: n / c for k, n in packet.items()}
            basis[i] = v, packet
            break
    return basis


def reduce(basis, rhs):
    active = {k: Q(v) for k, v in rhs.items()}
    leftover, answer = {}, {}
    while active:
        k = min(active)
        if k not in basis:
            leftover[k] = active.pop(k)
            continue
        col, packet = basis[k]
        c = active[k]
        scaled_add(active, col, -c)
        scaled_add(answer, packet, c)
    return leftover, answer


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    r = a.results
    files = {
        "null_charge": r / "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        "global_charge": r / "physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json",
        "target": r / "physical-fk-frozen-uniform-curled-image-20261120/sealed.json",
    }
    raw = {k: v.read_bytes() for k, v in files.items()}
    hashes = {k: sha256(v).hexdigest() for k, v in raw.items()}
    data = {k: json.loads(v) for k, v in raw.items()}
    cl, global_b = data["null_charge"], data["global_charge"]
    gamma, cinv = cl["gamma_columns"], cl["C_inverse_columns"]
    assert gamma == global_b["gamma_columns"]
    assert hashes["null_charge"] == data["target"]["input_sha256"]["clifford"]
    b = global_b["translation_i_coefficients"]
    shift = [gamma[i][0][0] for i in range(11)]
    assert all((s ^ t) == shift[i] for i in range(11) for s, (t, _) in enumerate(gamma[i]))
    shift_c, = {a0 ^ spin for a0, (spin, _) in enumerate(cinv)}
    bracket = []
    for a0, (j, c) in enumerate(cinv):
        row = []
        for a1, (k, d) in enumerate(cinv):
            item = [c*d*x for x in b[j][k]]
            assert sum(item[:2]) == cl["D_bracket_imaginary_coefficients"][a0][a1]
            row.append(item)
        bracket.append(row)

    forms = [sum(1 << i for i in seq) for seq in combinations(range(11), 3)]
    form_shift = {}
    bank = {}
    for mask in forms:
        positions = [i for i in range(11) if mask >> i & 1]
        form_shift[mask] = shift[positions[0]] ^ shift[positions[1]] ^ shift[positions[2]]
        for s in range(32):
            bank[mask, s] = {(w.bit_length()-1, t): v for (w, t), v in trace2(gamma, mask, s).items()}

    def tap(form, hole, i):
        spin, factor = cinv[i]
        source = ALL ^ (1 << i) ^ (1 << hole)
        _, sign = insert(i, source)
        return {(hole, m, s): sign * factor * v for (m, s), v in bank[form, spin].items()}

    def source_column(label):
        form, i, j = label
        return tap(form, j, i) | tap(form, i, j)

    def tag(destination):
        hole, axis, spin = destination
        return hole ^ shift[axis] ^ spin

    def psi_relation(psi):
        rhs = {}
        for hole, col in psi.items():
            # T^2 W^2/2 = 72 I + 18 W T on spinor one-forms.
            out = {k: 72*v for k,v in col.items()}
            scaled_add(out, w_metric(gamma, t_gamma(gamma, col)), 18)
            for (axis, spin), value in out.items():
                add(rhs, (hole, axis.bit_length()-1, spin), value)
        return rhs

    form = (0, 1, 2)
    mask = sum(1 << i for i in form)
    assert mask == data["target"]["top_form_mask_for_independent_target_lift"]
    rhs_all = {}
    target_psi = {}
    axis_tags = {paxis: form_shift[mask] ^ shift[paxis] for paxis in range(11)}
    for paxis in range(11):
        witness = target_witness(cl, form, paxis)
        assert witness == data["target"]["suite"][paxis]
        psi = defaultdict(dict)
        for word, axis, spin, n, d in witness["gravitino"]:
            h = (ALL ^ word).bit_length() - 1
            psi[h][1 << axis, spin] = Q(n, d)
        target_psi[paxis] = psi
        rhs = psi_relation(psi)
        for a0, (spin, conv) in enumerate(cinv):
            for hole in range(32):
                contract = Q(bracket[a0][hole][paxis], 2) * conv * (-1)**(31-hole)
                if contract:
                    for (mu, s), coeff in bank[mask, spin].items():
                        add(rhs, (hole, mu, s), -contract*coeff)
        rhs_all[paxis] = rhs
        assert all(tag(k) == axis_tags[paxis] for k in rhs)

    def columns(sector):
        for form0 in forms:
            for i, j in combinations(range(32), 2):
                if form_shift[form0] ^ i ^ j ^ shift_c != sector:
                    continue
                label = (form0, i, j)
                col = source_column(label)
                assert all(tag(row) == sector for row in col)
                yield label, col

    bases = {sector: exact_pivots(columns(sector)) for sector in sorted(set(axis_tags.values()))}
    controls = [{"xor_sector": sector, "exact_column_rank": len(basis)} for sector, basis in bases.items()]

    def epsilon_row(paxis, hole):
        return psi_relation({hole: {(1 << paxis, hole ^ form_shift[mask]): 1}})

    def quotient_axis(paxis, rhs):
        v, _ = reduce(bases[axis_tags[paxis]], rhs)
        return {(paxis, *k): z for k, z in v.items()}

    # One common ordinary spinor gauge parameter, not one per momentum axis.
    epsilon_rhs = {}
    for paxis, rhs in rhs_all.items():
        scaled_add(epsilon_rhs, quotient_axis(paxis, rhs), -1)
    epsilon_columns = []
    for hole in range(32):
        col = {}
        for paxis in range(11):
            scaled_add(col, quotient_axis(paxis, epsilon_row(paxis, hole)), 1)
        epsilon_columns.append((hole, col))
    epsilon_basis = exact_pivots(epsilon_columns)
    epsilon_left, epsilon = reduce(epsilon_basis, epsilon_rhs)
    if epsilon_left:
        raise AssertionError(("strict independent target gauge compatibility", len(epsilon_basis), epsilon_left))
    gauge = { (ALL ^ (1 << hole), hole ^ form_shift[mask]): value
              for hole, value in epsilon.items() }
    # Twice symmetric product with a unit covector reproduces the literal
    # metric rule for each momentum coefficient with the SAME parameter.
    xi = {}
    for (_, word, charge, i, j), value in metric_rule(
        {}, {(1, word, 0, spin): z for (word, spin), z in gauge.items()}, cl
    ).items():
        assert i == 0
        xi[word, charge, j] = value / (2 if j == 0 else 1)
    eta = {}
    for (word, spin), value in gauge.items():
        for charge in range(32):
            out, sign = insert(charge, word)
            if sign:
                add(eta, (out, charge, spin), sign * value)
    correction = {}
    replay_counts = {}
    for paxis, rhs0 in rhs_all.items():
        rhs = dict(rhs0)
        for hole, value in epsilon.items():
            scaled_add(rhs, epsilon_row(paxis, hole), value)
        residual, coeffs = reduce(bases[axis_tags[paxis]], rhs)
        assert not residual
        replay = {}
        for label, value in coeffs.items():
            scaled_add(replay, source_column(label), value)
        assert replay == rhs
        actual_psi = {(1, ALL ^ (1 << h), axis.bit_length()-1, t): z
                      for h, row in target_psi[paxis].items() for (axis, t), z in row.items()}
        for (word, spin), value in gauge.items():
            add(actual_psi, (1, word, paxis, spin), value)
        metric = {(1, word, i, j): Q(n, d)
                  for word, i, j, n, d in data["target"]["suite"][paxis]["metric"]}
        forward = metric_rule(metric, actual_psi, cl)
        expected_forward = {(1, word, charge, *sorted((paxis, j))): value*(2 if paxis == j else 1)
                            for (word, charge, j), value in xi.items()}
        assert forward == expected_forward
        reverse = {(ALL, charge, mu, spin): value for (charge, mu, spin), value in
                   flux_columns(gamma, form, paxis).items()}
        for (_, word, mu, spin), value in actual_psi.items():
            for charge in range(32):
                out, sign = insert(charge, word)
                if sign:
                    add(reverse, (out, charge, mu, spin), sign * value)
        assert reverse == {(word, charge, paxis, spin): value
                           for (word, charge, spin), value in eta.items()}
        replay_counts[paxis] = [len(forward), len(reverse)]
        correction[paxis] = [[*label, value.numerator, value.denominator]
                             for label, value in sorted(coeffs.items())]
    seal = {
        "schema": "11d-uniform-square-zero-strict-uncurled-target-lift-v1",
        "input_sha256": hashes,
        "source_is_independent_potential_target_not_typed_frame": True,
        "top_constant_form": list(form),
        "first_order_ordinary_form_corrections_by_p_axis": correction,
        "common_ordinary_gravitino_gradient_parameter": [
            [ALL ^ (1 << hole), hole ^ form_shift[mask], value.numerator, value.denominator]
            for hole, value in sorted(epsilon.items())],
        "common_gradient_parameter_rank": len(epsilon_basis),
        "explicit_gravity_gauge_residual_terms_by_axis": replay_counts,
        "exact_elimination_controls": controls,
        "normalized_relation": "T^2 C^{-1} d A = (T^2 W^2/2) v",
        "scope": "Both actual uncurled gravity laws, ordinary Euler, curled descendant and the "
                 "strict derivative relation on the independent potential target. Does not verify "
                 "the optional uncurled form law or a lift of these positive-order potentials "
                 "through the literal typed source.",
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(seal, indent=2, sort_keys=True) + "\n")
    print("Strict derivative relation attained:", {p: len(x) for p,x in correction.items()})


if __name__ == "__main__":
    main()
