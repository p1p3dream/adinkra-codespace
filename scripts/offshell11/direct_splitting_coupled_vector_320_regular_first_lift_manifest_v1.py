#!/usr/bin/env python3
"""Export the exact opposite-null first correction as regular theta-four sources."""

from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_coupled_vector_320_theta4_separator_v1 as vector
import direct_splitting_coupled_vector_320_theta2_transverse_first_lift_v1 as prior
import direct_splitting_fourform330_d1_320_theta4_image as old
import direct_splitting_fourform330_d1_320_theta4_lowering as lower
import direct_splitting_fourform330_d1_320_null_lowtype as low
import direct_splitting_fourform330_d1_320_p_lift_obstruction as lift
import direct_splitting_fourform330_d1_320_jet_witness as jet
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
LOW = BASE / "null320_lowtype.json"
FIRST = BASE / "coupled_vector_320_theta2_transverse_first_lift_v1.json"
ADAPTER = BASE / "coupled_vector_320_regular_theta3_defect_replay_v1.json"
PHASE = (ROOT / "docs/11d-offshell-work/P06" /
         "actual-image-curvature-fourform-grade24-h3-type768-highest.json")
OUT = BASE / "coupled_vector_320_regular_first_lift_manifest_v1.json"
PAYLOAD = BASE / "coupled_vector_320_regular_first_lift_manifest_v1.json.gz"
SCALE = 2880


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def gaussian(value):
    re, im = int(value.real), int(value.imag)
    assert value == complex(re, im)
    return re, im


def add_source(out, source, factor):
    for key, value in source.items():
        re, im = gaussian(value)
        out[key] += complex(factor * re, factor * im)


def main():
    assert not OUT.exists() and not PAYLOAD.exists()
    first = json.loads(FIRST.read_text())
    saved = json.loads(LOW.read_text())
    assert first["passed"] and saved["passed"]
    assert json.loads(ADAPTER.read_text())["passed"]
    weights = {int(index): int(numerator * SCALE // denominator)
               for index, numerator, denominator in
               first["nonzero_correction_terms"]}
    assert all(numerator * SCALE % denominator == 0
               for _, numerator, denominator in
               first["nonzero_correction_terms"])
    assert sorted(weights) == [4, 5, 8, 9, 10, 27, 34, 35]
    phase = json.loads(PHASE.read_text())[
        "abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = old.spinor_maps(g, c, phase, cd.charge_dual())
    modules = json.loads(gzip.open(lower.PAYLOAD, "rt").read())["modules"]
    lower_receipt = json.loads(lower.OUT.read_text())
    form_source = defaultdict(complex)
    vector_source = defaultdict(complex)
    index = 0
    for branch in old.LABELS:
        label = branch[:2] if branch.startswith("84") else branch
        length = lower.LENGTHS[label]
        exts = list(itertools.combinations(range(9), length))
        transformed = {ext: old.vector_transport(ext, branch)
                       for ext in exts}
        for j, copy_label in enumerate(
                lower_receipt["modules"][label]["copy_labels"]):
            if index in weights:
                assert list(first["correction_column_labels"][index]) == [
                    branch, *copy_label]
                source = old.source_column(
                    [row[j] for row in modules[label]], exts,
                    transformed, spinor)
                add_source(form_source, source, weights[index])
            index += 1
    assert index == 30
    scalar_seed = json.loads(vector.HIGHEST.read_text())[
        "modules"]["4"]["2"]["scalar"]["basis"][0]
    records = [[[rad, act, value, 1]
                for rad, act, value in scalar_seed]]
    for index, leg in ((34, 0), (35, 1)):
        assert first["correction_column_labels"][index] == [
            "scalar", 2, 0, leg]
        source = old.source_column(records, [()], {(): {leg: 1}}, spinor)
        add_source(vector_source, source, weights[index])
    form_source = {key: value for key, value in form_source.items() if value}
    vector_source = {key: value for key, value in vector_source.items() if value}
    entries = []
    for (axes, mask), value in sorted(form_source.items()):
        re, im = gaussian(value)
        entries.append(["form", list(axes), int(mask), re, im])
    for (axis, mask), value in sorted(vector_source.items()):
        re, im = gaussian(value)
        entries.append(["vector", int(axis), int(mask), re, im])
    assert all(int(entry[2]).bit_count() == 4 for entry in entries)
    # Independent source assembly must reproduce the complete first-lift
    # target equation, not just the saved selected minor.
    gamma = [g[1] + g[6], g[1] - g[6]] + h
    metric = [1, -1] + [1] * 9
    dual = [c @ matrix @ (-c) for matrix in gamma]
    actions = {}
    for axes, _ in form_source:
        if axes in actions:
            continue
        _, u = jet.matrices(gamma, c, metric, axes)
        actions[axes] = [[(axis, alpha, complex(u[axis][alpha, beta]))
                          for axis in range(11) for alpha in range(32)
                          if u[axis][alpha, beta]]
                         for beta in range(32)]
    vector_actions = {axis: [[(axis, alpha, complex(c[alpha, beta]))
                              for alpha in range(32) if c[alpha, beta]]
                             for beta in range(32)]
                      for axis in range(11)}
    image_form = old.projected_derivative(form_source, actions, dual, metric)
    image_vector = old.projected_derivative(vector_source, vector_actions,
                                            dual, metric)
    leading = lift.source_matrices(low.channel_sources(g, c, h),
                                   saved["kernel_basis"][0])
    _, defect = lift.defect(leading, gamma, c, metric, dual, c @ g[6])
    checked = 0
    for key in set(defect) | set(image_form) | set(image_vector):
        want = defect.get(key, (0, 0))
        a = image_form.get(key, (0, 0))
        b = image_vector.get(key, (0, 0))
        assert (SCALE * want[0] + a[0] + b[0],
                SCALE * want[1] + a[1] + b[1]) == (0, 0)
        checked += 1
    PAYLOAD.write_bytes(gzip.compress(
        (json.dumps(entries, separators=(",", ":")) + "\n").encode(),
        compresslevel=9, mtime=0))
    result = {
        "schema": "coupled-vector-320-regular-first-lift-manifest-v1",
        "passed": True,
        "momentum_direction": "w1",
        "source_scale": SCALE,
        "source_weight_by_archived_column": weights,
        "form_theta4_terms": len(form_source),
        "vector_theta4_terms": len(vector_source),
        "target_cells_exactly_zero": checked,
        "payload": str(PAYLOAD.relative_to(ROOT)),
        "payload_sha256": sha(PAYLOAD),
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (LOW, FIRST, ADAPTER, PHASE,
                                      lower.PAYLOAD, lower.OUT, vector.HIGHEST,
                                      Path(prior.__file__), Path(old.__file__),
                                      Path(lower.__file__), Path(low.__file__),
                                      Path(lift.__file__), Path(jet.__file__),
                                      Path(scalar.__file__), Path(cd.__file__),
                                      Path(__file__))},
        "boundary": "Exact first opposite-null theta-four source manifest and complete first-lift target replay. No later recurrence, full constrained kernel, Fhat image or intrinsic null lattice.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "form_terms": len(form_source),
                      "vector_terms": len(vector_source),
                      "target_cells": checked}))


if __name__ == "__main__":
    main()
