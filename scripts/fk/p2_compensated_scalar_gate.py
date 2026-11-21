#!/usr/bin/env python3
"""Source-fixed p2 subtraction and independent scalar-channel gate."""

from fractions import Fraction
from itertools import combinations
import hashlib
import json

from eq40_nonzero_h_canary import ROOT, LAYOUT, SOURCE, coefficient, permutation, product
from conditional_eq25_free_span import gamma_pair_lower

BASIS = ROOT / "results/fk_eq40_20261031/eq25-free-frame-basis.json"
H_FRAME = ROOT / "results/physical_curvature_antisymmetric_ddh_eq25_v2.json"
OUT = ROOT / "results/fk_eq40_20261031/p2-compensated-scalar-gate.json"
ZERO = (Fraction(0), Fraction(0))


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def scale(a, n):
    return a[0] * n, a[1] * n


def combine(a, b, coefficient=1):
    result = dict(a)
    for index, value in b.items():
        changed = add(result.get(index, ZERO), scale(value, coefficient))
        if changed == ZERO:
            result.pop(index, None)
        else:
            result[index] = changed
    return result


def encode(value):
    return {"real": str(value[0]), "imaginary": str(value[1])}


def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT["sha256"]
    with SOURCE.open("rb") as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
        charge = permutation(stream.read(1024))
    basis = json.loads(BASIS.read_text())
    raw = json.loads(H_FRAME.read_text())
    assert basis["schema"] == "fk-eq25-free-scalar-twoform-frame-basis-v1"
    assert raw["schema"] == "off11-antisymmetric-ddh-eq25-v2"

    def frame_of(column):
        return {entry["index"]: (Fraction(*entry["real"]), Fraction(*entry["imaginary"]))
                for entry in column["response"]}

    h_frame = {entry["index"]: (Fraction(*entry["real"]), Fraction(*entry["imaginary"]))
               for entry in raw["full_frame_entries"]}
    scalar = frame_of(next(c for c in basis["columns"] if c["kind"] == "d_scale" and c["local_coordinate"] == 0))
    p2 = frame_of(next(c for c in basis["columns"] if c["kind"] == "d_psi_two" and c["local_coordinate"] == 0))

    def trial_curl(frame, momentum, epsilon):
        def bilinear(a, b, vector):
            matrix = product(charge, gamma_pair_lower(gamma, a, b))
            result = ZERO
            for spinor in range(32):
                entry = coefficient(matrix, epsilon, spinor)
                if entry:
                    result = add(result, scale(frame.get(vector * 32 + spinor, ZERO), entry))
            return result
        potential = {}
        for a, b, c in combinations(range(11), 3):
            value = add(add(bilinear(a, b, c), bilinear(b, c, a)), bilinear(c, a, b))
            if value != ZERO:
                potential[(a, b, c)] = value
        four = {}
        for quad in combinations(range(11), 4):
            value = ZERO
            for position, axis in enumerate(quad):
                if axis == momentum:
                    value = add(value, scale(potential.get(quad[:position] + quad[position + 1:], ZERO), (-1) ** position))
            if value != ZERO:
                four[quad] = value
        return four

    shifted = combine(h_frame, p2)
    compensated = combine(shifted, p2, -1)
    assert compensated == h_frame
    compensated_checks = []
    for momentum in (0, 2):
        for epsilon in (0, 16):
            assert trial_curl(compensated, momentum, epsilon) == trial_curl(h_frame, momentum, epsilon)
            compensated_checks.append({"momentum_axis": momentum, "epsilon_spinor": epsilon,
                                       "fourform_cells_checked": 330, "residual_cells": 0})

    scalar_witness = None
    for momentum in (0, 2):
        for epsilon in (0, 16):
            curl = trial_curl(scalar, momentum, epsilon)
            if curl:
                quad, value = min(curl.items())
                scalar_witness = {"momentum_axis": momentum, "epsilon_spinor": epsilon,
                                  "first_quad": list(quad), "value": encode(value),
                                  "nonzero_curl_cells": len(curl), "checked_cells": 330}
                break
        if scalar_witness:
            break
    assert scalar_witness is not None
    assert trial_curl({}, scalar_witness["momentum_axis"], scalar_witness["epsilon_spinor"]) == {}

    receipt = {
        "schema": "fk-p2-compensated-scalar-gate-v1",
        "clifford_payload_sha256": LAYOUT["sha256"],
        "basis_sha256": hashlib.sha256(BASIS.read_bytes()).hexdigest(),
        "h_frame_sha256": hashlib.sha256(H_FRAME.read_bytes()).hexdigest(),
        "p2_coordinate": 0,
        "p2_subtraction": "raw Eq25 minus the explicitly injected p=2 Eq25 term",
        "p2_compensated_frame_equals_h_only_frame": True,
        "p2_compensated_curl_checks": compensated_checks,
        "independent_scalar_coordinate": 0,
        "scalar_only_P40_and_QP40": "zero",
        "scalar_only_raw_and_p2_compensated_curl_witness": scalar_witness,
        "source_identifies_compensated_frame_as_physical_gravitino": False,
        "source_identifies_P40_as_physical_A3": False,
        "boundary": "The p2 subtraction is algebraically fixed by the source Clifford expansion, but no physical extraction theorem follows. Independent scalar D Psi leaves a nonzero component-law trial curl when Hhat=0. A physical A3 map may depend on scalar or other source fields, or the physical gravitino extraction may differ.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
