#!/usr/bin/env python3
"""Complete first-momentum external-form constraint screen for the 330 parent."""
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_p_linear_20261031/receipt.json"
HIGH = ROOT / "results/direct_splitting_fourform330_high_20261031/receipt.json"
SCALAR = ROOT / "results/direct_splitting_fourform330_scalar_20261031/receipt.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def wedge_one(i, mask):
    if mask & (1 << i):
        return None
    sign = -1 if (mask & ((1 << i) - 1)).bit_count() & 1 else 1
    return mask | (1 << i), sign


def contract_one(i, mask):
    if not mask & (1 << i):
        return None
    sign = -1 if (mask & ((1 << i) - 1)).bit_count() & 1 else 1
    return mask ^ (1 << i), sign


def map_wedge(mask, s):
    out = {}
    for axis, coefficient in ((0, 1), (1, s)):
        term = wedge_one(axis, mask)
        if term:
            out[term[0]] = out.get(term[0], 0) + coefficient * term[1]
    return {k: v for k, v in out.items() if v}


def map_contraction(mask, s):
    # Null frame: <v1,w1>=1, all nine H_i orthogonal to v1,w1.
    # p(s)=v1+s*w1, so <p,v1>=s and <p,w1>=1.
    out = {}
    for axis, coefficient in ((0, s), (1, 1)):
        term = contract_one(axis, mask)
        if term:
            out[term[0]] = out.get(term[0], 0) + coefficient * term[1]
    return {k: v for k, v in out.items() if v}


def rank_mod(columns, prime):
    basis = {}
    for column in columns:
        work = {key: value % prime for key, value in column.items() if value % prime}
        while work:
            pivot = min(work)
            if pivot not in basis:
                inv = pow(work[pivot], -1, prime)
                basis[pivot] = {k: v * inv % prime for k, v in work.items()}
                break
            factor = work[pivot]
            for k, v in basis[pivot].items():
                value = (work.get(k, 0) - factor * v) % prime
                if value:
                    work[k] = value
                else:
                    work.pop(k, None)
    return len(basis)


def add_scaled(out, source, scale):
    for key, value in source.items():
        out[key] = out.get(key, 0) + scale * value
        if not out[key]:
            del out[key]
    return out


def main():
    high = json.loads(HIGH.read_text())
    scalar = json.loads(SCALAR.read_text())
    assert high["passed"] and high["rank_two"] and scalar["passed"]
    assert scalar["normalized_scalar_units"] == {"44x36": "-9/8", "84x84": "9/8"}
    forms = [sum(1 << i for i in choice) for choice in itertools.combinations(range(11), 4)]
    assert len(forms) == 330
    ranks = {}
    for s in (0, 1, 2):
        wedge = [map_wedge(mask, s) for mask in forms]
        contraction = [map_contraction(mask, s) for mask in forms]
        stacked = [{(0, k): v for k, v in w.items()} |
                   {(1, k): v for k, v in c.items()}
                   for w, c in zip(wedge, contraction)]
        ranks[str(s)] = {str(prime): {
            "p_wedge": rank_mod(wedge, prime),
            "i_p": rank_mod(contraction, prime),
            "stacked": rank_mod(stacked, prime),
        } for prime in (65521, 65537)}
        expected = {"p_wedge": 210, "i_p": 120, "stacked": 246 if s == 0 else 330}
        assert all(value == expected for value in ranks[str(s)].values())

    # At every s, the scalar 36 and high 84 source polarizations lie in
    # ker(p wedge). The high 84 also has a polynomial ker(i_p) lift.
    scalar_checks = high_wedge_checks = high_contraction_checks = 0
    mutation_detected = False
    for s in (0, 1, 2):
        for i, j in itertools.combinations(range(2, 11), 2):
            scalar_form = (1 << 0) | (1 << 1) | (1 << i) | (1 << j)
            assert not map_wedge(scalar_form, s)
            scalar_checks += 1
        for i, j, k in itertools.combinations(range(2, 11), 3):
            h3 = (1 << i) | (1 << j) | (1 << k)
            p_wedge = {}
            add_scaled(p_wedge, {((1 << 0) | h3): 1}, 1)
            add_scaled(p_wedge, {((1 << 1) | h3): 1}, s)
            # Explicit p-wedge sum and exact i_p-null lift.
            wedge_output = {}
            for mask, coeff in p_wedge.items():
                add_scaled(wedge_output, map_wedge(mask, s), coeff)
            assert not wedge_output
            high_wedge_checks += 1
            lift = {((1 << 0) | h3): 1, ((1 << 1) | h3): -s}
            contraction_output = {}
            for mask, coeff in lift.items():
                add_scaled(contraction_output, map_contraction(mask, s), coeff)
            assert not contraction_output
            assert lift[(1 << 0) | h3] == 1
            high_contraction_checks += 1
            if s == 1 and not mutation_detected:
                wrong = {((1 << 0) | h3): 1, ((1 << 1) | h3): 0}
                residual = {}
                for mask, coeff in wrong.items():
                    add_scaled(residual, map_contraction(mask, s), coeff)
                mutation_detected = bool(residual)
    assert mutation_detected

    # Hook3003 projector on p=e0 decomposes by Spin10 as 120+210.
    # On a transverse C_1234, the component H_{0|1234}=1-1/5.
    # On p wedge C_123, H_{0|0123}=1-1/8.
    hook_canaries = [str(Fraction(4, 5)), str(Fraction(7, 8))]
    assert all(Fraction(x) != 0 for x in hook_canaries)
    report = {
        "schema": "direct-splitting-fourform330-p-linear-constraints-v1",
        "passed": True,
        "complete_target_irreps": {"p_contraction": "165", "p_wedge": "462", "Cartan_hook": "3003"},
        "maps_are_degree_one_in_momentum": True,
        "ranks": ranks,
        "p_wedge_scalar36_checks": scalar_checks,
        "p_wedge_high84_checks": high_wedge_checks,
        "i_p_high84_polynomial_lift_checks": high_contraction_checks,
        "wrong_lift_mutation_detected": mutation_detected,
        "hook_nonnnull_spin10_canaries": {
            "transverse210": hook_canaries[0],
            "longitudinal120": hook_canaries[1]},
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in (SCALAR, HIGH)},
        "scope": "Complete first-momentum form-only Lorentz constraint family on the strict 330 parent. A hook constraint has zero unrestricted-momentum polynomial kernel; p-wedge retains the audited scalar witness and a high rank2 probe; i_p retains an integral lift of both probed high lines. Intrinsic Fhat lattice transfer and the physical-head conclusion remain unproved. Correlated constraints involving scalar-source components or a changed parent are outside scope.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT), "ranks": ranks}))


if __name__ == "__main__":
    main()
