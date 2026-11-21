#!/usr/bin/env python3
"""Lorentz-generator covariance controls for the explicit W320 return basis."""

import hashlib
import itertools
import json
import random
from pathlib import Path

from certify_charge_channel_basis import product
from p04_aux165_variance_canary import (A_DUAL, F_DUAL, P_DUAL,
                                        form_action, spin_action, vector_action)
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
BASIS = BASE / "w320_a3_return_degree1_explicit_basis_v1.json"
OUT = BASE / "w320_a3_return_degree1_covariance_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def action(axes):
    result = gate.C
    for axis in axes:
        result = product(result, gate.G[axis])
    return result


def coefficient(kind, triple, charge, momentum, vector, spin):
    if kind == "interior":
        if vector not in triple:
            return 0
        remainder = tuple(axis for axis in triple if axis != vector)
        target, sign = product(action(remainder), gate.G[momentum])[spin]
        return (gate.ETA[vector] * (-1 if triple.index(vector) % 2 else 1)
                * sign if target == charge else 0)
    assert kind == "contraction"
    if vector != momentum:
        return 0
    target, sign = action(triple)[spin]
    # Momentum is a primal vector in the archived variance convention.
    return gate.ETA[momentum] * sign if target == charge else 0


def main():
    assert not OUT.exists()
    basis = json.loads(BASIS.read_text())
    assert basis["passed"] and basis["two_by_two_determinant"] == -77
    assert A_DUAL and not F_DUAL and not P_DUAL
    triples = list(itertools.combinations(range(11), 3))
    rng = random.Random(32020261101)
    samples = [(0, 0, 0, 1), (0, 0, 3, 1), (7, 2, 3, 11), (1, 3, 0, 7)]
    samples += [(rng.randrange(32), rng.randrange(11),
                 rng.randrange(11), rng.randrange(32)) for _ in range(8)]
    checks = {"interior": 0, "contraction": 0}
    for kind in checks:
        for a, b in itertools.combinations(range(11), 2):
            for charge, momentum, vector, spin in samples:
                lhs = {}
                for triple in triples:
                    value = coefficient(kind, triple, charge, momentum, vector, spin)
                    if value:
                        for target, factor in form_action(a, b, triple).items():
                            lhs[target] = lhs.get(target, 0) + factor * value
                lhs = {key: value for key, value in lhs.items() if value}
                target_charge, charge_factor = spin_action(gate.G, a, b, charge)
                target_spin, spin_factor = spin_action(gate.G, a, b, spin)
                rhs = {}
                for triple in triples:
                    value = (charge_factor * coefficient(
                        kind, triple, target_charge, momentum, vector, spin)
                        + spin_factor * coefficient(
                            kind, triple, charge, momentum, vector, target_spin))
                    for target, factor in vector_action(a, b, momentum, P_DUAL):
                        value += factor * coefficient(kind, triple, charge,
                                                      target, vector, spin)
                    for target, factor in vector_action(a, b, vector, F_DUAL):
                        value += factor * coefficient(kind, triple, charge,
                                                      momentum, target, spin)
                    if value:
                        rhs[triple] = value
                assert lhs == rhs, (kind, a, b, charge, momentum, vector, spin)
                checks[kind] += 1
    assert checks == {"interior": 660, "contraction": 660}
    result = {
        "schema": "direct-p04-w320-a3-return-degree1-covariance-v1",
        "passed": True,
        "lorentz_generators": 55,
        "charge_momentum_vector_spinor_samples_per_generator": len(samples),
        "checks": checks,
        "return_conventions": {
            "interior": "eta[vector] exterior-interior sign times C Gamma_remainder Gamma_momentum",
            "contraction": "eta[momentum] Kronecker(vector,momentum) times C Gamma_threeform",
        },
        "relation_to_explicit_basis_at_e0": "The interior map matches the explicit-basis response; the covariant contraction map is its negative, an immaterial basis rescaling.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (BASIS, Path(gate.__file__), Path(__file__))},
        "scope": "Deterministic exact Lorentz-generator canary for both explicit degree-one return tensors, not a proof of off-shell closure or gauge descent.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checks)


if __name__ == "__main__":
    main()
