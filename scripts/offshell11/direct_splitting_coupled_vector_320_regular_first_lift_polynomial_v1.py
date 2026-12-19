#!/usr/bin/env python3
"""Complete regular-source first-lift replay at transverse holdout momenta."""

from __future__ import annotations

import gzip
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
LOW = BASE / "null320_lowtype.json"
V = BASE / "coupled_vector_320_regular_first_lift_v_manifest_v1.json"
W = BASE / "coupled_vector_320_regular_first_lift_manifest_v1.json"
OUT = BASE / "coupled_vector_320_regular_first_lift_polynomial_v1.json"
SCALE = 5760


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(receipt):
    path = ROOT / receipt["payload"]
    assert sha(path) == receipt["payload_sha256"]
    form, vector = {}, {}
    for kind, axes, mask, re, im in json.loads(gzip.decompress(path.read_bytes())):
        assert int(mask).bit_count() == 4
        if kind == "form":
            form[(tuple(axes), int(mask))] = complex(re, im)
        else:
            assert kind == "vector"
            vector[(int(axes), int(mask))] = complex(re, im)
    assert len(form) == receipt["form_theta4_terms"]
    assert len(vector) == receipt["vector_theta4_terms"]
    return form, vector, path


def combine(a, b, scale):
    out = defaultdict(complex)
    for key, value in a.items():
        out[key] += value
    for key, value in b.items():
        out[key] += scale * value
    return {key: value for key, value in out.items() if value}


def main():
    assert not OUT.exists()
    vr, wr = json.loads(V.read_text()), json.loads(W.read_text())
    saved = json.loads(LOW.read_text())
    assert vr["passed"] and wr["passed"] and saved["passed"]
    assert vr["source_scale"] == SCALE
    assert wr["source_scale"] * 2 == SCALE
    vf, vv, vp = source(vr)
    wf, wv, wp = source(wr)
    g, c, h = scalar.frame()
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
    all_axes = {axes for axes, _ in vf} | {axes for axes, _ in wf}
    actions = {}
    for axes in all_axes:
        _, u = jet.matrices(gamma, c, metric, axes)
        actions[axes] = [[(axis, alpha, complex(u[axis][alpha, beta]))
                          for axis in range(11) for alpha in range(32)
                          if u[axis][alpha, beta]]
                         for beta in range(32)]
    vector_actions = {axis: [[(axis, alpha, complex(c[alpha, beta]))
                              for alpha in range(32) if c[alpha, beta]]
                             for beta in range(32)]
                      for axis in range(11)}
    leading = lift.source_matrices(low.channel_sources(g, c, h),
                                   saved["kernel_basis"][0])
    holdouts = []
    for s in (2, -1):
        # U4(s)=(V_manifest+2*s*W_manifest)/5760.
        form = combine(vf, wf, 2 * s)
        vector = combine(vv, wv, 2 * s)
        image_form = old.projected_derivative(form, actions, dual, metric)
        image_vector = old.projected_derivative(vector, vector_actions,
                                                dual, metric)
        _, defect = lift.defect(leading, gamma, c, metric, dual,
                                c @ (g[1] + s * g[6]))
        keys = set(defect) | set(image_form) | set(image_vector)
        for key in keys:
            want = defect.get(key, (0, 0))
            a = image_form.get(key, (0, 0))
            b = image_vector.get(key, (0, 0))
            assert (SCALE * want[0] + a[0] + b[0],
                    SCALE * want[1] + a[1] + b[1]) == (0, 0)
        holdouts.append({"s": s, "full_target_keys": len(keys),
                         "form_theta4_terms": len(form),
                         "vector_theta4_terms": len(vector),
                         "complete_projected_residual_zero": True})
    result = {
        "schema": "coupled-vector-320-regular-first-lift-polynomial-v1",
        "passed": True,
        "source_formula": "U4(s)=(V_manifest+2*s*W_manifest)/5760",
        "finite_order": "P320 D(U2+t U4(s))=0 through t^1 for p=t(v1+s*w1)",
        "holdouts": holdouts,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (LOW, V, W, vp, wp,
                                      Path(old.__file__), Path(low.__file__),
                                      Path(lift.__file__), Path(jet.__file__),
                                      Path(scalar.__file__), Path(__file__))},
        "boundary": "Complete polynomial first-order lift only. Orders two through fifteen, old source constraints, intrinsic Fhat image, gauge quotient and off-shell closure remain open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "holdouts": holdouts}))


if __name__ == "__main__":
    main()
