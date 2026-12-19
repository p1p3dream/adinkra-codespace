#!/usr/bin/env python3
"""Exact one-coordinate N_old row on three covariant strict source channels."""

from __future__ import annotations

import hashlib
import json
import struct
from collections import defaultdict
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import vector_grade14_odd16_n2_probe as raw
import vector_grade14_strict_source_44_channel as source44
import vector_grade14_strict_source_m_row_exact as exact
import vector_grade14_strict_source_b8_probe as b8
import vector_grade14_transverse_scalar_coordinate_charge_dual as cd

OUT = ROOT / "results/direct_splitting_grade14_strict_source_n_row_20261031/receipt.json"
ANCHOR = (3 << 8) | 188


def b8_integer_terms():
    receipt = json.loads((cd.WEYL / "receipt.json").read_text())
    out = defaultdict(int)
    for vector in (1, 6):
        blob = (cd.WEYL / f"physical-vector-{vector:02d}.bin").read_bytes()
        if hashlib.sha256(blob).hexdigest() != receipt["binary_payload_sha256_by_physical_vector"][str(vector)]:
            raise AssertionError("B8 Weyl input drift")
        _, index, count, denominator, _ = struct.unpack_from("<IIIII", blob, 8)
        if index != vector or denominator != 130:
            raise AssertionError("B8 Weyl header")
        for j in range(count):
            _, mask, coefficient = struct.unpack_from("<BIq", blob, 28 + 13 * j)
            out[mask] += coefficient
    return [(mask, value) for mask, value in out.items() if value]


def b8_anchor(v, terms, t):
    output = (0, 0)
    for mask, coefficient in terms:
        for state, value in v.items():
            target, factor = b8.act_word(mask, state, t)
            if factor and target == ANCHOR:
                output = (output[0] + coefficient * factor * value[0],
                          output[1] + coefficient * factor * value[1])
    return output


def b8_apply_int(v, terms, t):
    out = {}
    for mask, coefficient in terms:
        for state, value in v.items():
            target, factor = b8.act_word(mask, state, t)
            if not factor:
                continue
            old = out.get(target, (0, 0))
            out[target] = (old[0] + coefficient * factor * value[0],
                           old[1] + coefficient * factor * value[1])
    return {key: value for key, value in out.items() if value != (0, 0)}


def subtract_scaled(v, w, scale):
    out = dict(v)
    for key, value in w.items():
        old = out.get(key, (0, 0))
        out[key] = old[0] - scale * value[0], old[1] - scale * value[1]
    return {key: value for key, value in out.items() if value != (0, 0)}


def main():
    for path, digest in ((cd.GAMMA, cd.GAMMA_SHA), (cd.SCREEN, cd.SCREEN_SHA),
                         (cd.JOIN, cd.JOIN_SHA), (cd.WEYL / "receipt.json", cd.WEYL_SHA),
                         (source44.REPS, source44.REPS_SHA)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise AssertionError(f"input drift {path}")
    t = cd.charge_dual()
    channels = raw.source_channels(t) + [source44.channel(0, t)]
    _, inverse_columns = cd.read_join()
    terms = b8_integer_terms()
    mixed = exact.project({59294: (1, 0)}, 3)
    mixed_b8 = b8_apply_int(mixed, terms, t)
    branch_672 = subtract_scaled(mixed_b8, mixed, 15360)
    branch_complement = subtract_scaled(mixed_b8, mixed, -84480)
    if not branch_672 or not branch_complement or subtract_scaled(
            b8_apply_int(branch_672, terms, t), branch_672, -84480):
        raise AssertionError("exact two-branch B8 normalization calibration")
    rows = []
    for channel, offset in zip(channels, (44, 44, 0)):
        source = exact.source_component(channel, 0, 63, inverse_columns, offset)
        q3 = exact.project(source, 3)
        numerator = b8_anchor(q3, terms, t)
        reference = q3.get(ANCHOR, (0, 0))
        residual = (numerator[0] - 15360 * reference[0],
                    numerator[1] - 15360 * reference[1])
        rows.append({"source_support": len(source), "q3_support": len(q3),
                     "q3_anchor": list(reference), "b8_numerator_anchor": list(numerator),
                     "n_old_residual_numerator_anchor": list(residual)})
    a, b, c = [tuple(x["n_old_residual_numerator_anchor"]) for x in rows]
    if a == (0, 0) or b != a or c != (0, 0):
        raise AssertionError("N_old strict source row witness")
    result = {
        "schema": "direct-splitting-grade14-strict-source-N-row-exact-v1",
        "passed": True,
        "source_spinor": 0, "vector_component": 0, "third_fock_column": 63,
        "first_two_fock_anchor": [3, 188],
        "q3_projector": "product_(m=0..8,m!=3)((2q)^2-4m^2)",
        "old_B8_normalization": "B8_old=(L_v1+L_w1)*65/8=B8_Weyl_integer_numerator/16",
        "source_residual_row": "N X4=N X2 !=0; N X44=0",
        "rows": rows,
        "b8_integer_terms": len(terms),
        "exact_mixed_q3_control": {
            "input_fock_state": 59294,
            "q3_support": len(mixed),
            "nonzero_672_branch_support": len(branch_672),
            "nonzero_complement_branch_support": len(branch_complement),
            "polynomial": "(B8_num-15360)(B8_num+84480)=0 on the mixed control",
        },
        "boundary": "Exact one-coordinate row. Promotion to full N intertwiner row relies on Spin9 equivariance, odd-radical parity and multiplicity-one of Hom(16,V9 tensor 672 tensor 84). Full source kernel at other radical grades remains separate.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "residual_nonzero": a != (0, 0),
                      "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
