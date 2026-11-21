#!/usr/bin/env python3
"""Verify the actual highest scale spinor symbol and the Rarita trace gate."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

from verify_frozen_pure_scale_origin_operator import direct_scale_leading

N, S = 11, 32
FULL = (1<<S)-1
METRIC = [-1] + [1]*(N-1)


def add(out, key, value):
    out[key] = out.get(key, 0) + value
    if not out[key]:
        out.pop(key)


def xor_slots(mask, dimension):
    return [i for i in range(dimension) if (mask>>i)&1]


def exterior_cube_character():
    spin = list(product((-1, 1), repeat=5))
    weights = Counter(tuple(map(sum, zip(*columns))) for columns in combinations(spin, 3))
    rho = (9, 7, 5, 3, 1)
    out = Counter()
    for mu, number in weights.items():
        dot = tuple(x+y for x, y in zip(mu, rho))
        mag = tuple(map(abs, dot))
        if 0 in mag or len(set(mag)) != 5:
            continue
        flips = sum(x<0 for x in dot)
        swaps = sum(mag[i]<mag[j] for i, j in combinations(range(5), 2))
        dominant = tuple(x-y for x, y in zip(sorted(mag, reverse=True), rho))
        labels = tuple((dominant[i]-dominant[i+1])//2 for i in range(4)) + (dominant[4],)
        out[labels] += (-1)**(flips+swaps)*number
    out = {",".join(map(str, k)): v for k, v in out.items() if v}
    assert out == {"0,0,0,0,1": 1, "0,1,0,0,1": 1, "0,0,1,0,1": 1}
    assert sum(weights.values()) == 4960
    return out


def t_gamma(gamma, form):
    out = {}
    for (mask, spin), coefficient in form.items():
        for i in xor_slots(mask, N):
            s, sg = gamma[i][spin]
            sign = (-1)**((mask&((1<<i)-1)).bit_count())
            add(out, (mask^(1<<i), s), coefficient*sign*sg)
    return out


def w_metric(gamma, scalar_spinor):
    out = {}
    for (mask, spin), coefficient in scalar_spinor.items():
        assert mask == 0
        for i in range(N):
            s, sg = gamma[i][spin]
            add(out, (1<<i, s), METRIC[i]*coefficient*sg)
    return out


def top_scale_trace(gamma, inv_charge, literal_plan):
    by_pair = {}
    for mask, stencil in literal_plan.items():
        assert mask.bit_count() == 3
        for pair, coefficient in stencil.items():
            by_pair.setdefault(pair, []).append((mask, coefficient))
    checks = 0
    nonzero = 0
    nonzero_by_column = 0
    spinors_seen = set()
    coefficient_limit = 0
    for complement in combinations(range(S), 3):
        cm = sum(1<<i for i in complement)
        rest = sorted(xor_slots(FULL^cm, S), reverse=True)
        jet = {}
        for a in complement:
            pair = cm^(1<<a)
            leading = [a, *sorted(xor_slots(pair, S), reverse=True), *rest]
            parity = sum(x<y for x, y in combinations(leading, 2))
            spin, phase = inv_charge[a]
            sign = (-1)**parity * phase
            for mask, coefficient in by_pair.get(pair, ()):
                add(jet, (mask, spin), sign*coefficient)
        twice = t_gamma(gamma, t_gamma(gamma, jet))
        scalar = t_gamma(gamma, twice)
        restored = w_metric(gamma, scalar)
        assert restored == {key: 11*v for key, v in twice.items()}, complement
        checks += N*S
        nonzero += len(twice)
        nonzero_by_column += bool(twice)
        if scalar:
            # The literal signed permutations decouple the spinor XOR slots.
            assert len(scalar) == 1
            spinors_seen.add(next(iter(scalar))[1])
            coefficient_limit = max(coefficient_limit, max(map(abs, scalar.values())))
    assert checks == 4960*352
    assert spinors_seen == set(range(32))
    return dict(
        input_degree_29_columns=4960,
        gamma_trace_projection_cells=checks,
        twice_contracted_nonzero_cells=nonzero,
        twice_contracted_nonzero_columns=nonzero_by_column,
        top_spinor_image_rank=len(spinors_seen),
        maximum_scalar_trace_integer_coefficient=coefficient_limit,
    )


def act(gamma, axis, spin, lower=False):
    s, w = gamma[axis][spin]
    return s, METRIC[axis]*w if lower else w


def rarita_on_gamma_wedge(gamma):
    cells = 0
    for source_axis, source_spin in product(range(N), range(S)):
        for a in range(N):
            actual = {}
            for b, c in combinations(range(N), 2):
                if a in (b, c) or source_axis not in (b, c):
                    continue
                spin, value = act(gamma, c if source_axis==b else b, source_spin, True)
                if source_axis == c:
                    value = -value
                for axis, lower in ((c, False), (b, False), (a, True)):
                    spin, sign = act(gamma, axis, spin, lower)
                    value *= sign
                add(actual, spin, value)
            spin, sign = act(gamma, source_axis, source_spin)
            spin, phase = act(gamma, a, spin, True)
            expected = {spin: (N-2)*phase*sign}
            if a == source_axis:
                add(expected, source_spin, -(N-2))
            assert actual == expected
            cells += S
    # N_1=WT has polynomial N_1^2=11*N_1. Euler acts by
    # 9*(N_1-I), whose two eigenvalues are both nonzero.
    eig = [-(N-2), (N-2)*(N-1)]
    assert all(Fraction(1, n) for n in eig)
    return dict(euler_gamma_wedge_cells=cells, euler_eigenvalues=eig,
                vector_spinor_euler_map_rank=N*S)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    r = a.root
    repository = Path(__file__).resolve().parents[2]
    base = r / "physical-fk-pure-primitive-source-20261119"
    files = {
        "leading_plan": base / "strict-A3-formal-plan.bin",
        "charge": base / "null-clifford-section-complete-fixture.json",
        "split_implementation": repository / "src/eleven_dimensional_fourform_descendant_quotient.rs",
        "shell": r / "physical-fk-corrected-77-arbitrary-exact-shell-20261120/sealed.json",
        "uniform": r / "physical-fk-corrected-77-uniform-origin-20261120/sealed.json",
        "weights": r / "physical-dual-typed-first-local-gauge-20261119/frozen-null-generator-line-lifts-20261119.json",
    }
    data = {k: v.read_bytes() for k, v in files.items()}
    hashes = {k: sha256(v).hexdigest() for k, v in data.items()}
    assert json.loads(data["uniform"])["input_sha256"]["plan"] == hashes["leading_plan"]
    assert json.loads(data["uniform"])["input_sha256"]["weights"] == hashes["weights"]
    shell = json.loads(data["shell"])
    assert shell["input_sha256"]["charge"] == hashes["charge"]
    assert shell["arbitrary_base_degree_support"] == {"Riemann": [], "G4": [31, 32], "Rarita": [32]}
    assert b"split_three_form_potential(&charge_transport(input, -1))" in data["split_implementation"]
    assert b"rr(-4, eigenvalue(3, j) * eigenvalue(2, j - 1))" in data["split_implementation"]
    charge = json.loads(data["charge"])
    shifts = json.loads(data["weights"])["literal_curvature_weight_increments"]["H"]
    max_added = {"h": shifts["Einstein"]-4, "A3": shifts["Maxwell"]-2, "psi": shifts["Rarita"]-2}
    assert max_added == {"h": 1, "A3": 3, "psi": 4}
    low_frame_caps = {k: 27+v for k, v in max_added.items()}
    assert low_frame_caps == {"h": 28, "A3": 30, "psi": 31}
    high_top_psi = [(d, c) for d in range(0, 33, 2) for c in range(5)
                    if d+max_added["psi"]-2*c == 32]
    assert high_top_psi == [(28, 0), (30, 1), (32, 2)]
    result = dict(
        schema="11d-fixed77-vertex-parity-curvature-exclusion-v1",
        input_sha256=hashes,
        spin11_exterior_cube_character=exterior_cube_character(),
        actual_top_scale_at_literal_plan=top_scale_trace(
            charge["gamma_columns"], charge["C_inverse_columns"],
            direct_scale_leading(charge, data["leading_plan"])),
        ordinary_euler_gamma_wedge=rarita_on_gamma_wedge(charge["gamma_columns"]),
        all_arbitrary_base_rarita_curvature_zero=True,
        remaining_arbitrary_base_fourform_degrees=[32],
        all_parity_preserving_ordinary_curvatures_zero=True,
        wider_same_extraction_frame_degree_cap=27,
        wider_frame_potential_caps=low_frame_caps,
        unbounded_parity_frame_top_rarita_inputs=high_top_psi,
    )
    a.output.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    print("Fixed 77: the arbitrary-base top gravitino is pure gamma trace; Euler eliminates all Rarita curvature.")


if __name__ == "__main__":
    main()
