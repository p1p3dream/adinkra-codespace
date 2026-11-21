#!/usr/bin/env python3
"""Independent exact reduced d0 image of one theta-ten correction source."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta6_image as sextic
import direct_splitting_fourform330_d1_320_theta4_image as bridge
import direct_splitting_fourform330_scalar_gate as scalar
import p06_grade24_h3_type768_physical_source as adapter
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "theta10_k3_126_copy0_j3_128_image.json"
TRANSPORT = BASE / "theta10_source_k3_126_copy0_transport.json"
TARGET = BASE / "theta9_pair_j3_128.json"
W320 = BASE / "theta9_w320_physical_highest.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "theta10_k3_126_copy0_j3_128_image_independent_audit.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def orientation(word):
    if len(set(word)) != len(word):
        return 0
    return -1 if sum(word[i] > word[j] for i in range(len(word))
                     for j in range(i+1, len(word))) & 1 else 1


def gaussian(value):
    a, b = int(round(value.real)), int(round(value.imag))
    assert value == complex(a, b)
    return a, b


def multiply(x, y):
    return (x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0])


def main():
    primary = json.loads(PRIMARY.read_text())
    transport = json.loads(TRANSPORT.read_text())
    target = json.loads(TARGET.read_text())
    w320 = json.loads(W320.read_text())
    assert all(x["passed"] for x in (primary, transport, target, w320))
    payload = ROOT/transport["payload"]
    assert sha(payload) == transport["payload_sha256"]
    with gzip.open(payload, "rt") as stream:
        rows = json.load(stream)["rows"]
    assert len(rows) == 126
    phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    g, c, h = scalar.frame()
    spinor = bridge.spinor_maps(g, c, phase, cd.charge_dual())
    gamma = [g[1]+g[6], g[1]-g[6]]+h
    metric = [1, -1]+[1]*9
    dual = [c@matrix@(-c) for matrix in gamma]
    projected = sextic.projected_actions(gamma, c, metric, dual)
    forms = list(itertools.combinations(range(11), 4))
    form_index = {form:i for i,form in enumerate(forms)}
    inverse = defaultdict(list)
    for formid, form in enumerate(forms):
        for beta, actions in enumerate(projected[form]):
            for a, alpha, coefficient in actions:
                inverse[a, alpha, beta].append((formid, gaussian(coefficient)))
    B = np.kron(np.diag(metric), -c)
    covectors = []
    for index in w320["blocks"]["128"]["selected_independent_seed_indices"]:
        vector = np.zeros(352, dtype=complex)
        for a, alpha, re, im in w320["blocks"]["128"]["projected_basis_sparse"][index]:
            vector[a*32+alpha] = complex(re, im)
        covectors.append([(i, gaussian(z)) for i,z in enumerate(vector@B) if z])
    assert len(covectors) == 2
    query = defaultdict(list)
    for spin_copy, covector in enumerate(covectors):
        for exterior_copy, pivot in enumerate(target["exterior_pivot_rows"]):
            tmask = pivot["physical_mask"]
            rowid = 28*spin_copy+exterior_copy
            for flat, (wr, wi) in covector:
                a, alpha = divmod(flat, 32)
                for beta in range(32):
                    if tmask >> beta & 1:
                        continue
                    smask = tmask | (1 << beta)
                    wedge_sign = -1 if (smask & ((1 << beta)-1)).bit_count() & 1 else 1
                    for formid, (ar, ai) in inverse[a, alpha, beta]:
                        real, imag = multiply((wr,wi), (ar,ai))
                        real *= wedge_sign
                        imag *= wedge_sign
                        if real or imag:
                            query[formid, smask].append((rowid, real, imag))
    exts = list(itertools.combinations(range(9), 4))
    ext_index = {ext:i for i,ext in enumerate(exts)}
    physical_forms = [None]*126
    for ext in exts:
        paired = tuple(sorted(8-i for i in ext))
        gram = 1
        for i in ext:
            gram *= 4 if i == 4 else 2
        assert 32 % gram == 0
        inverse_gram = 32//gram
        output = defaultdict(lambda: (0,0))
        for choice in itertools.product(*(adapter.vector_numerators(i) for i in ext)):
            axes = tuple(2+axis for axis,_ in choice)
            sign = orientation(axes)
            if not sign:
                continue
            factor = 2*inverse_gram*sign
            for _,value in choice:
                factor *= value
            formid = form_index[tuple(sorted(axes))]
            z = output[formid]
            fr, fi = gaussian(factor)
            output[formid] = (z[0]+fr, z[1]+fi)
        physical_forms[ext_index[paired]] = [(formid, value)
                                              for formid,value in output.items() if value != (0,0)]
    assert all(value is not None for value in physical_forms)
    queried_masks = {mask for _, mask in query}
    values = [[Fraction(0), Fraction(0)] for _ in range(56)]
    records = matched = hits = 0
    mutation = None
    for extid, copies in enumerate(rows):
        assert len(copies) == 1
        for radical, active, numerator, denominator in copies[0]:
            mapped = [spinor[0][i] for i in radical]+[spinor[1][i] for i in active]
            labels = [i for i,_ in mapped]
            phase_value = orientation(labels)
            for _, pair in mapped:
                phase_value *= complex(*pair)
            smask = sum(1 << i for i in labels)
            records += 1
            if smask not in queried_masks:
                continue
            matched += 1
            phase_pair = gaussian(phase_value)
            for formid, form_pair in physical_forms[extid]:
                for rowid, ar, ai in query.get((formid, smask), ()):
                    vr, vi = multiply(multiply(phase_pair, form_pair), (ar, ai))
                    values[rowid][0] += Fraction(numerator*vr, denominator)
                    values[rowid][1] += Fraction(numerator*vi, denominator)
                    hits += 1
                    if mutation is None and (vr or vi):
                        mutation = [extid, radical, active, rowid, vr, vi]
    encoded = [[[value.numerator, value.denominator] for value in pair] for pair in values]
    assert records == 811008
    assert matched == primary["source_masks_reaching_target_query"] == 34
    assert hits == primary["source_action_hits"] == 212
    assert encoded == primary["projected_d0_values_rational_pairs"]
    assert sum(any(value for value in pair) for pair in values) == 7
    assert values[0] == [Fraction(5808), Fraction(0)]
    assert mutation == primary["single_record_coefficient_plus_one_mutation_delta"]
    residual = target["projected_momentum_values"]
    minor = (Fraction(residual[0][0])*values[28][0]
             -Fraction(residual[28][0])*values[0][0])
    assert minor == 43178065920
    report = {
        "schema": "direct-splitting-fourform330-theta10-first-image-independent-audit-v1",
        "passed": True,
        "abstract_records": records,
        "relevant_source_masks": matched,
        "exact_action_hits": hits,
        "all_56_rational_target_coordinates_match": True,
        "nonzero_target_coordinates": 7,
        "first_nonzero": [0, 0, 5808, 0],
        "defect_column_two_row_minor": str(minor),
        "single_record_mutation_delta": mutation,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY, TRANSPORT, payload, TARGET, W320, PHASE)},
        "scope": "One theta-ten k3/type126/copy0 correction column projected to complete theta-nine j3/type128 coordinates. This one-column nonproportionality is not a 444-channel image rank or lift verdict.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
