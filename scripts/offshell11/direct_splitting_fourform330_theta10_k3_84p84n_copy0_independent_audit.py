#!/usr/bin/env python3
"""Independent exact 84p and 84n copy0 target-sector transport."""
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
PRIMARY_P = BASE / "theta10_direct_k3_84p_copy0_j3_128.json"
PRIMARY_N = BASE / "theta10_direct_k3_84n_copy0_j3_128.json"
TARGET = BASE / "theta9_pair_j3_128.json"
W320 = BASE / "theta9_w320_physical_highest.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
OUT = BASE / "theta10_k3_84p84n_copy0_j3_128_independent_audit.json"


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
    primaries = {"84p": json.loads(PRIMARY_P.read_text()),
                 "84n": json.loads(PRIMARY_N.read_text())}
    target = json.loads(TARGET.read_text())
    w320 = json.loads(W320.read_text())
    assert all(x["passed"] for x in (*primaries.values(), target, w320))
    assert all(x["copy"] == 0 and x["external_type"] == "84" for x in primaries.values())
    assert primaries["84p"]["transport_payload_sha256"] == primaries["84n"]["transport_payload_sha256"]
    payload = ROOT/primaries["84p"]["transport_payload"]
    assert sha(payload) == primaries["84p"]["transport_payload_sha256"]
    with gzip.open(payload, "rt") as stream:
        rows = json.load(stream)["rows"]
    assert len(rows) == 84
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
    exts = list(itertools.combinations(range(9), 3))
    ext_index = {ext:i for i,ext in enumerate(exts)}
    physical_forms = {branch: [None]*84 for branch in primaries}
    for ext in exts:
        paired = tuple(sorted(8-i for i in ext))
        gram = -1  # wedge-degree-three inverse Gram sign
        for i in ext:
            gram *= 4 if i == 4 else 2
        assert 32 % gram == 0
        inverse_gram = 32//gram
        for branch in primaries:
            output = defaultdict(lambda: (0,0))
            for choice in itertools.product(*(adapter.vector_numerators(i) for i in ext)):
                axes = tuple(2+axis for axis,_ in choice)
                numerator = 1
                for _, value in choice:
                    numerator *= value
                for first_axis, sign in ((0,1),(1,1 if branch=="84p" else -1)):
                    word = (first_axis,)+axes
                    orient = orientation(word)
                    if not orient:
                        continue
                    formid = form_index[tuple(sorted(word))]
                    fr, fi = gaussian(sign*inverse_gram*orient*numerator)
                    zr, zi = output[formid]
                    output[formid] = zr+fr, zi+fi
            physical_forms[branch][ext_index[paired]] = [(formid, value)
                for formid, value in output.items() if value != (0,0)]
    assert all(all(value is not None for value in forms)
               for forms in physical_forms.values())
    queried_masks = {mask for _, mask in query}
    values = {branch: [[Fraction(0), Fraction(0)] for _ in range(56)]
              for branch in primaries}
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
            for branch in primaries:
                for formid, form_pair in physical_forms[branch][extid]:
                    for rowid, ar, ai in query.get((formid, smask), ()):
                        vr, vi = multiply(multiply(phase_pair, form_pair), (ar, ai))
                        values[branch][rowid][0] += Fraction(numerator*vr, denominator)
                        values[branch][rowid][1] += Fraction(numerator*vi, denominator)
                        if branch == "84p":
                            hits += 1
                        if mutation is None and branch == "84p" and (vr or vi):
                            mutation = [extid, radical, active, rowid, vr, vi]
    assert records == 288288 and matched == 10 and hits == 88
    for branch, primary in primaries.items():
        encoded = [[[value.numerator, value.denominator] for value in pair]
                   for pair in values[branch]]
        assert encoded == primary["projected_d0_values_rational_pairs"]
        assert records == primary["source_records_checked"]
        assert matched == primary["source_masks_reaching_query"]
        assert hits == primary["action_hits"]
    assert any(any(pair) for pair in values["84p"])
    assert all(not any(pair) for pair in values["84n"])
    # Changing the relative sign of e1 in 84n gives the 84p line.
    assert any(any(pair) for pair in values["84p"])
    report = {
        "schema": "direct-splitting-fourform330-theta10-k3-84p84n-copy0-independent-v1",
        "passed": True,
        "abstract_records": records,
        "relevant_source_masks": matched,
        "exact_action_hits": hits,
        "all_56_rational_target_coordinates_match_both_branches": True,
        "nonzero_target_coordinates": {branch: sum(any(value for value in pair)
                                                     for pair in column)
                                       for branch, column in values.items()},
        "first_nonzero_84p": next([i, *map(int, pair)] for i, pair in enumerate(values["84p"])
                                  if any(pair)),
        "84n_relative_sign_mutation_recovered_84p_nonzero": True,
        "single_record_mutation_delta": mutation,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (PRIMARY_P, PRIMARY_N, payload, TARGET, W320, PHASE)},
        "scope": "One theta-ten k3/type84/copy0 source, both 84p and 84n physical embeddings, independently projected to all56 theta-nine j3/type128 target coordinates. The 84n line cancels on this sector, while 84p does not. Other source copies, target blocks and momentum lift remain open.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True)+"\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
