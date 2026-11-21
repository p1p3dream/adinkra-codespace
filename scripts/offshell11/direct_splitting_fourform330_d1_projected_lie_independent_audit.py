#!/usr/bin/env python3
"""Independent Cartesian Spin9 Lie test of the repaired projected-D map."""
from __future__ import annotations

import gzip
import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

import direct_splitting_fourform330_d1_320_theta4_independent_audit as old
import direct_splitting_fourform330_d1_320_theta4_lowering as four
import direct_splitting_fourform330_d1_320_theta6_lowering as six
from direct_splitting_fourform330_d1_320_theta4_full_relation_independent_audit import full_derivative
from direct_splitting_fourform330_d1_spinor_variance_independent_audit import lie_action, sign

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
PRIMARY = BASE / "primal_variance_canary.json"
OUT = BASE / "projected_lie_independent_audit.json"
J_SIGNS = (1, -1, 1, -1, -1, 1, -1, 1, 1, -1, 1, -1, -1, 1, -1, 1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def target_residual(image, spin, i, j, mutate_alpha=False):
    alpha = spin if mutate_alpha else -spin.T
    residual = defaultdict(complex)
    for (vector, component, triple), pair in image.items():
        coefficient = complex(*pair)
        mask = sum(1 << bit for bit in triple)
        if vector == 2 + i:
            residual[(2 + j, component, mask)] -= coefficient
        elif vector == 2 + j:
            residual[(2 + i, component, mask)] += coefficient
        for new in np.flatnonzero(alpha[:, component]):
            residual[(vector, int(new), mask)] += coefficient * alpha[new, component]
        for position, bit in enumerate(triple):
            lower = -1 if (mask & ((1 << bit) - 1)).bit_count() & 1 else 1
            reduced = mask ^ (1 << bit)
            for new in np.flatnonzero(spin[:, bit]):
                if reduced >> int(new) & 1:
                    continue
                word = [x for x in range(32) if reduced >> x & 1] + [int(new)]
                residual[(vector, component, reduced | (1 << int(new)))] += (
                    coefficient * lower * sign(word) * spin[new, bit])
    return sum(value != 0 for value in residual.values())


def main():
    p = json.loads(PRIMARY.read_text())
    assert p["passed"]
    g, c, gamma, eta, dual = old.frame()
    transformed = old.spinor_transport(g, c)
    repaired = [[(transformed[f][15 - i][0],
                  transformed[f][15 - i][1] * J_SIGNS[15 - i]) for i in range(16)]
                for f in range(2)]
    external = list(itertools.combinations(range(9), 2))
    pairing = old.coeval(2)
    physical = {ex: old.ext_physical(ex, "36") for ex in external}
    sources = {}
    for degree, module in ((4, four), (6, six)):
        with gzip.open(module.PAYLOAD, "rt") as handle:
            payload = json.load(handle)["modules"]
        records = [row[0] for row in payload["36"]]
        source = old.make_source(records, external, pairing, physical, repaired)
        assert len(source) == p["sources"][str(degree)]["support"]
        sources[degree] = source
    source_checks = {}
    for i, j in itertools.combinations(range(9), 2):
        spin = gamma[2 + i] @ gamma[2 + j] / 2
        vector = np.zeros((9, 9), dtype=complex)
        # The source and theta exterior actions use the same physical
        # Cartesian generator in this coefficient convention.
        vector[j, i] = -1
        vector[i, j] = 1
        for degree in (4, 6):
            assert not lie_action(sources[degree], spin, vector)
        source_checks[f"{i},{j}"] = True
    actions = old.u_matrices(gamma, c, eta)
    image = full_derivative(sources[4], actions, dual, eta)
    assert len(image) == p["target_operator_equivariance"]["image_support"] == 10896
    target_checks = {}
    for i, j in itertools.combinations(range(9), 2):
        spin = gamma[2 + i] @ gamma[2 + j] / 2
        assert target_residual(image, spin, i, j) == 0
        target_checks[f"{i},{j}"] = True
    mutation = int(target_residual(image, gamma[2] @ gamma[3] / 2, 0, 1, True))
    assert mutation == p["target_operator_equivariance"]["wrong_alpha_H0_H1"] == 10896
    report = {
        "schema": "strict-fourform330-w320-projected-lie-independent-audit-v1",
        "passed": True,
        "theta4_source_support": len(sources[4]),
        "theta6_source_support": len(sources[6]),
        "theta4_projected_target_support": len(image),
        "cartesian_spin9_source_generator_checks_each_degree": len(source_checks),
        "cartesian_spin9_projected_target_generator_checks": len(target_checks),
        "wrong_primal_target_alpha_mutation_residual": mutation,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path) for path in
                         (PRIMARY, four.PAYLOAD, six.PAYLOAD, old.GAMMA, old.SCREEN)},
        "scope": "Independent corrected representative source and target Lie covariance, including target dual-alpha sign mutation. Full30/105 map covariance, higher theta lift, C_sigma and Fhat remain separate.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
