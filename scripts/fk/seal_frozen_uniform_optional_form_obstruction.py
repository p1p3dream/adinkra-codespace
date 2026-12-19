#!/usr/bin/env python3
"""Replay a nonnull last-band obstruction to the optional uncurled form law."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from seal_frozen_frame29_top_form import insert
from seal_frozen_uniform_curled_image import target_witness
from stage_frozen_frame28_first_curl import cliff_wedge
from stage_frozen_frame28_top_rarita import ALL


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    files = {
        "clifford": "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        "translation": "physical-fk-unchanged-descendant-prolongation-20261119/global-translation-20261119.json",
        "target": "physical-fk-frozen-uniform-curled-image-20261120/sealed.json",
    }
    raw = {k: (a.results / f).read_bytes() for k, f in files.items()}
    data = {k: json.loads(v) for k, v in raw.items()}
    cl, trans = (data[k] for k in ("clifford", "translation"))
    gamma, inv = cl["gamma_columns"], cl["C_inverse_columns"]
    assert gamma == trans["gamma_columns"]
    b = trans["translation_i_coefficients"]
    for i, (s, u) in enumerate(inv):
        for j, (t, v) in enumerate(inv):
            assert u*v*sum(b[s][t][:2]) == cl["D_bracket_imaginary_coefficients"][i][j]
    form, gauge_mask = (0, 1, 2), 3
    word = ALL ^ (1 << 0) ^ (1 << 31)
    assert insert(31, word) == (ALL ^ (1 << 0), 1)
    assert insert(0, word) == (ALL ^ (1 << 31), 1)
    rows = []
    coefficients = {}
    for axis in (2, 3):
        w = target_witness(cl, form, axis)
        assert w == data["target"]["suite"][axis]
        assert gauge_mask < (1 << axis)  # both central wedge signs are positive
        for leg in (2, 3):
            mask = gauge_mask | (1 << leg)
            local = []
            for hole, charge in [(0, 31), (31, 0)]:
                s, c = inv[charge]
                t, d = inv[hole]
                v = {(1 << i, k): Q(n, den) for pbw, i, k, n, den in w["gravitino"]
                     if pbw == ALL ^ (1 << hole)}
                ww = cliff_wedge(gamma, cliff_wedge(gamma, v))
                # Convert the charge back from the transported spinor. D0 A1 has
                # the same coefficient in both rows, against the common PBW word.
                flux = Q(c, 2)*ww.get((mask, s), 0)
                intrinsic = Q(d*b[s][t][axis], 2)*(-1)**(31-hole) if mask == 7 else Q(0)
                local.append((hole, charge, flux, intrinsic))
            value = (local[0][2]-local[0][3]) - (local[1][2]-local[1][3])
            coefficients[axis, leg] = value
            rows.append({
                "p_axis": axis, "form_mask": mask,
                "untransported_rows": [[h, ch, str(v), str(z)] for h, ch, v, z in local],
                "antisymmetric_residual": str(value),
            })
    assert list(coefficients.values()) == [0, 0, 0, -1]
    # At ell=e²+e³ the coefficient of ell wedge the row difference is
    # ell_2 R_013 - ell_3 R_012. The nonzero value survives the quotient
    # by ANY form gauge at this ell, not only a common linear gauge.
    wedge = sum(coefficients[axis, 3] - coefficients[axis, 2] for axis in (2, 3))
    assert wedge == -1
    receipt = {
        "schema": "11d-uniform-uncurled-form-nonnull-last-band-obstruction-v2",
        "input_sha256": {k: sha256(v).hexdigest() for k, v in raw.items()},
        "constant_form_axes": list(form),
        "shared_gauge_twoform_mask": gauge_mask,
        "correction_source_pbw_word": word,
        "rows": rows,
        "last_band_nonnull_anchor": {
            "covector": [0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0],
            "norm_squared": 2, "wedge_row_form_mask": 15, "wedge_row": str(wedge),
            "transverse_form_representation_dimension": 120,
            "transverse_metric_representation_dimensions": [1, 54],
        },
        "scope": "The surviving nonnull quotient row excludes transverse three-form input "
                 "and is inequivalent to both transverse metric types. The full homogeneous "
                 "last band on every uniform momentum jet therefore has zero ordinary curvature "
                 "under all three uncurled laws. No arbitrary nonuniform-jet claim is made.",
    }
    a.output.parent.mkdir(parents=True, exist_ok=True)
    a.output.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print("At the nonnull anchor e²+e³, the p-wedge of the antisymmetric residual has coefficient -1.")


if __name__ == "__main__":
    main()
