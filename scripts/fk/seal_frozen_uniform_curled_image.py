#!/usr/bin/env python3
"""Verify the literal uniform-jet image and the independent uncurled target lift."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path

from compile_high_frame_first_momentum_head import gamma_word, metric_rule, SIG
from seal_corrected_77_vertex_parity import add
from seal_frozen_frame29_top_form import insert
from stage_frozen_frame28_top_rarita import ALL


def flux_columns(gamma, form, paxis):
    if paxis in form:
        return {}
    axes = tuple(sorted((*form, paxis)))
    sign = (-1) ** axes.index(paxis)
    out = {}
    for mu in range(11):
        for d in range(32):
            s, z = gamma_word(gamma, (mu, *axes), d)
            add(out, (d, mu, s), Q(SIG[mu] * sign * z, 12))
            if mu in axes:
                j = axes.index(mu)
                s, z = gamma_word(gamma, axes[:j] + axes[j + 1:], d)
                add(out, (d, mu, s), -Q(sign * (-1)**j * z, 4))
    return out


def target_witness(cl, form, paxis):
    """Solve coefficientwise at order paxis, not at a specialized momentum."""
    g = cl["gamma_columns"]
    flux = flux_columns(g, form, paxis)
    psi = {}
    for (d, mu, s), coeff in flux.items():
        rest = ALL ^ (1 << d)
        full, sign = insert(d, rest)
        assert full == ALL
        add(psi, (1, rest, mu, s), -sign * coeff)
    actual = dict(flux)
    for (_, rest, mu, s), coeff in psi.items():
        d = (ALL ^ rest).bit_length() - 1
        full, sign = insert(d, rest)
        assert full == ALL
        add(actual, (d, mu, s), sign * coeff)
    assert not actual

    # Reconstruct the degree-30 metric from all possible forced insertions.
    spin_term = metric_rule({}, psi, cl)
    metric = {}
    for (_, out_mask, alpha, a, b), coeff in spin_term.items():
        assert out_mask.bit_count() == 31 and out_mask >> alpha & 1
        source_mask = out_mask ^ (1 << alpha)
        _, sign = insert(alpha, source_mask)
        key = (source_mask, a, b)
        value = -sign * coeff
        if key in metric:
            assert metric[key] == value, (form, paxis, key, metric[key], value)
        else:
            metric[key] = value
    forward = dict(spin_term)
    for (rest, a, b), coeff in metric.items():
        for alpha in range(32):
            mask, sign = insert(alpha, rest)
            if sign:
                add(forward, (1, mask, alpha, a, b), coeff * sign)
    assert not forward
    return {
        "momentum_axis": paxis, "flux_terms": len(flux),
        "metric_terms": len(metric), "gravitino_terms": len(psi),
        "actual_first_and_reverse_defects_zero": True,
        "metric": [[*k, v.numerator, v.denominator] for k, v in sorted(metric.items())],
        "gravitino": [[*k[1:], v.numerator, v.denominator] for k, v in sorted(psi.items())],
    }


def s(d):
    return comb(d + 10, 10) if d >= 0 else 0


def dim(n):
    i = n - 2
    return 165*s(i) - 55*s(i-1) + 11*s(i-2) - s(i-3)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    r = a.results
    d = r / "physical-fk-pure-primitive-source-20261119"
    files = {
        "clifford": d / "null-clifford-section-complete-fixture.json",
        "frame29": r / "physical-fk-frozen-frame29-top-form-20261120/sealed.json",
        "independent_potential_jets": r / "physical-fk-corrected-line-origin-flux-20261119/sealed.json",
        "ordinary_chart": r / "physical-component-curvature-quotient-20261119/chart-checks.json",
        "normalization": r / "physical-fk-frame28-literal-first-lift-20261120/global-uncurled-shell/global-uncurled-shell-sealed.json",
    }
    raw = {k: v.read_bytes() for k, v in files.items()}
    hashes = {k: sha256(v).hexdigest() for k, v in raw.items()}
    data = {k: json.loads(v) for k, v in raw.items()}
    frame = data["frame29"]
    assert frame["zero_order_metric_and_gravitino_vanish_on_witness"]
    assert frame["literal_characteristic_zero_witness"]["top_matter_rows"]
    assert frame["input_sha256"][files["clifford"].name] == hashes["clifford"]
    c = data["ordinary_chart"]["chart_checks"][0]
    assert c["ordinary_euler_kernel_mod_gauge"] == [0, 0, 0]
    assert c["ordinary_euler_ranks"] == [55, 120, 320]
    for row in data["independent_potential_jets"]["independent_ordinary_target_m_adic_jets"]:
        assert row["curvature_image_with_unchanged_descendant_on_regular_PBW_jet"] == [
            0, dim(row["momentum_nilpotence_order"]), 0]
    assert data["normalization"]["quotient_by_euler_descendant_and_full_uncurled_has_global_exact_shell_image"]

    # The same constant representative is used across all 11 coefficients.
    # Extend this one nonzero three-form to all 165 by Spin(11) covariance.
    form = (0, 1, 2)
    witnesses = [target_witness(data["clifford"], form, i) for i in range(11)]
    out = {
        "schema": "11d-frozen-uniform-curled-image-and-independent-uncurled-witness-v1",
        "input_sha256": hashes,
        "uniform_jet_dimensions": [[n, dim(n)] for n in range(1, 13)],
        "top_form_mask_for_independent_target_lift": sum(1 << i for i in form),
        "suite": witnesses,
        "scope": "Exact literal source image for curled laws. The full uncurled lifts are independent "
                 "target potentials; no positive-order literal source lift for those laws is asserted.",
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("Both literal target gravity defects vanish on all 11 first momentum coefficients.")


if __name__ == "__main__":
    main()
