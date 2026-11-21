#!/usr/bin/env python3
"""Exact obstruction to an unconditional P40 plus raw Eq25 assignment."""

from fractions import Fraction
from itertools import combinations
import hashlib
import json

from eq40_nonzero_h_canary import ROOT, LAYOUT, SOURCE, coefficient, metric, permutation, product
from conditional_eq25_free_span import gamma_pair_lower

BASIS = ROOT / "results/fk_eq40_20261031/eq25-free-frame-basis.json"
OUT = ROOT / "results/fk_eq40_20261031/eq40-eq25-p2-descent-obstruction.json"
ZERO = (Fraction(0), Fraction(0))


def qadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def qscale(a, n):
    return (a[0] * n, a[1] * n)


def encode(a):
    return {"real": str(a[0]), "imaginary": str(a[1])}


def main():
    assert hashlib.sha256(SOURCE.read_bytes()).hexdigest() == LAYOUT["sha256"]
    with SOURCE.open("rb") as stream:
        stream.seek(8 + 2 * 1024 * 8)
        gamma = [permutation(stream.read(1024)) for _ in range(11)]
        charge = permutation(stream.read(1024))
    basis = json.loads(BASIS.read_text())
    assert basis["schema"] == "fk-eq25-free-scalar-twoform-frame-basis-v1"

    def curl_susy(frame, momentum, epsilon):
        def bilinear(a, b, vector):
            action = product(charge, gamma_pair_lower(gamma, a, b))
            value = ZERO
            for spinor in range(32):
                coeff = coefficient(action, epsilon, spinor)
                if coeff:
                    value = qadd(value, qscale(frame.get(vector * 32 + spinor, ZERO), coeff))
            return value

        potential = {}
        for triple in combinations(range(11), 3):
            a, b, c = triple
            value = qadd(qadd(bilinear(a, b, c), bilinear(b, c, a)), bilinear(c, a, b))
            if value != ZERO:
                potential[triple] = value
        four = {}
        for quad in combinations(range(11), 4):
            value = ZERO
            for slot, axis in enumerate(quad):
                if axis == momentum:
                    value = qadd(value, qscale(potential.get(quad[:slot] + quad[slot + 1:], ZERO), (-1) ** slot))
            if value != ZERO:
                four[quad] = value
        return four

    witness = None
    for column in basis["columns"]:
        if column["kind"] != "d_psi_two":
            continue
        frame = {entry["index"]: (Fraction(*entry["real"]), Fraction(*entry["imaginary"]))
                 for entry in column["response"]}
        for momentum in (0, 2):
            for epsilon in (0, 16):
                four = curl_susy(frame, momentum, epsilon)
                if four:
                    quad, value = min(four.items())
                    witness = (column, frame, momentum, epsilon, four, quad, value)
                    break
            if witness:
                break
        if witness:
            break
    assert witness is not None
    column, frame, momentum, epsilon, four, quad, value = witness
    assert column["local_coordinate"] == 0
    # Independent source-formula check: p2 coordinate 0 is D_0 Psi_01.
    # Eq. (24) injects Gamma^0 Gamma^1 into D Delta, and Eq. (25)
    # contracts it with (Gamma_a C)^(0,delta), including i/32.
    direct_frame = {}
    injected = product(gamma[0], gamma[1])
    for vector in range(11):
        action = product(product(gamma[vector], charge), injected)
        for spinor in range(32):
            integer = coefficient(action, 0, spinor)
            if integer:
                direct_frame[vector * 32 + spinor] = (Fraction(0), Fraction(integer * metric(vector), 32))
    assert direct_frame == frame
    assert curl_susy({}, momentum, epsilon) == {}
    negated = {index: qscale(v, -1) for index, v in frame.items()}
    assert curl_susy(negated, momentum, epsilon) == {axes: qscale(v, -1) for axes, v in four.items()}

    receipt = {
        "schema": "fk-eq40-eq25-p2-unconditional-descent-obstruction-v1",
        "basis_sha256": hashlib.sha256(BASIS.read_bytes()).hexdigest(),
        "clifford_payload_sha256": LAYOUT["sha256"],
        "hypotheses": ["A3=c*P40(H_hat)", "psi=raw Eq25 frame", "independent p2 derivative-Lorentz coordinate allowed"],
        "input_H_hat": "zero",
        "P40_and_QP40": "zero for every scalar c",
        "p2_coordinate": column["local_coordinate"],
        "p2_input_coefficient": "1",
        "momentum_axis": momentum,
        "epsilon_spinor": epsilon,
        "frame_nonzero_cells": len(frame),
        "independent_eq25_source_formula_matches_basis": True,
        "curl_nonzero_cells": len(four),
        "first_nonzero_curl_quad": list(quad),
        "first_nonzero_curl_value": encode(value),
        "all_nonzero_curl_cells": [{"quad": list(axes), "value": encode(v)} for axes, v in sorted(four.items())],
        "zero_p2_control_residual_cells": 0,
        "negated_p2_control_flips_all_cells": True,
        "unconditional_joint_ansatz_passes": False,
        "physical_bridge_excluded": False,
        "boundary": "Fails only A3=c*P40 with unquotiented raw Eq25 frame on the independent p2 derivative-Lorentz orbit. A gauge-fixed, gauge-compensated, or different physical extraction is not excluded.",
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(OUT)
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
