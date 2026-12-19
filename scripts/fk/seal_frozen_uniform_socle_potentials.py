#!/usr/bin/env python3
"""Replay the full last-band graph of frozen strict potential classes."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from compile_high_frame_first_momentum_head import metric_rule
from seal_corrected_77_vertex_parity import add
from seal_frozen_frame29_top_form import insert
from stage_frozen_frame28_first_curl import cliff_wedge
from stage_frozen_frame28_top_rarita import ALL


def s(b):
    return comb(b+10, 10) if b >= 0 else 0


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    files = {
        "clifford": "physical-fk-pure-primitive-source-20261119/null-clifford-section-complete-fixture.json",
        "H28A31": "physical-fk-frozen-uniform-socle-potentials-20261120/sealed.json",
        "H29A32": "physical-fk-frozen-frame29-top-form-20261120/sealed.json",
        "metric_adjoint": "physical-fk-frame28-literal-first-lift-20261120/first-uncurled-reduction-sealed.json",
    }
    raw = {k: (a.results / f).read_bytes() for k, f in files.items()}
    data = {k: json.loads(b) for k, b in raw.items()}
    cl = data["clifford"]
    assert data["H28A31"]["characteristic_zero_rank_lower_bound"] == 5280
    assert data["H28A31"]["characteristic_zero_cokernel_dimension_upper_bound"] == 0
    assert data["H29A32"]["zero_order_metric_and_gravitino_vanish_on_witness"]
    assert data["metric_adjoint"]["compact_metric"]["partial_transpose_identity_cells"] == 123904
    inv = cl["C_inverse_columns"]
    charge = {s: (a, phase) for a, (s, phase) in enumerate(inv)}
    sizes = []
    for mu in range(11):
        for s0 in range(32):
            v = {(1, ALL, mu, s0): 1}
            intrinsic = metric_rule({}, v, cl)
            h = {}
            for (order, word, i, j, k), z in intrinsic.items():
                assert (order, word) == (1, ALL)
                source = ALL ^ (1 << i)
                _, sign = insert(i, source)
                add(h, (1, source, j, k), -z*sign)
            assert not metric_rule(h, v, cl)

            gamma = cl["gamma_columns"]
            want = {k: Q(z, 2) for k, z in
                    cliff_wedge(gamma, cliff_wedge(gamma, {(1 << mu, s0): 1})).items()}
            A = {}
            for (form, spin), z in want.items():
                i, phase = charge[spin]
                source = ALL ^ (1 << i)
                _, sign = insert(i, source)
                add(A, (source, form), z*sign*phase)
            replay = {}
            for (word, form), z in A.items():
                for i in range(32):
                    new, sign = insert(i, word)
                    if sign:
                        assert new == ALL
                        t, phase = inv[i]
                        add(replay, (form, t), z*sign*phase)
            assert replay == want
            sizes.append([mu, s0, len(h), len(A)])
    assert len(sizes) == 352
    dims = []
    for N in range(1, 13):
        b = N-1
        cols = [66*s(b)-11*s(b-1), 165*s(b)-55*s(b-1)+11*s(b-2)-s(b-3),
                352*s(b)-32*s(b-1)]
        dims.append([N, *cols, sum(cols)])
    assert [x[-1] for x in dims[:4]] == [583, 6315, 37411, 160390]
    out = {
        "schema": "11d-frozen-last-uniform-jet-band-actual-potential-classes-v1",
        "input_sha256": {k: sha256(v).hexdigest() for k, v in raw.items()},
        "literal_graph_controls": sizes,
        "parameter_order": ["top metric", "top three-form", "top gravitino", "joint dimension"],
        "dimensions_by_uniform_nilpotence_order": dims,
        "scope": "The last central band of the independent curvature-flat target under all "
                 "three uncurled laws is entirely reached by the original typed source. "
                 "The strict source relation is used for the attaining graph. This does not "
                 "classify earlier-band flat classes or lift the generic off-shell gauge arrow.",
    }
    a.output.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print("Verified all 352 top-gravitino graph columns; dimensions:", [q[-1] for q in dims[:4]])


if __name__ == "__main__":
    main()
