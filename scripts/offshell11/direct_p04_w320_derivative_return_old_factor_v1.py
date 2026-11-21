#!/usr/bin/env python3
"""Certify the spatial W320 derivative returns factor through old BF."""

import hashlib
import itertools
import json
from array import array
from pathlib import Path

from direct_p04_w320_a3_return_degree1_explicit_basis_v1 import action
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
OLD_COPY = BASE / "w320_s32_old_copy_identity_v1.json"
OUT = BASE / "w320_derivative_return_old_factor_v1.json"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    assert not OUT.exists()
    old_copy = json.loads(OLD_COPY.read_text())
    assert old_copy["passed"] and old_copy["BF_j_equals_minus_3_CGammaA_cells"] == 122880
    with SUPPORT.open("rb") as stream:
        bf_indices = array("h")
        bf_indices.fromfile(stream, 3840 * 3)
        bf_values = array("b")
        bf_values.fromfile(stream, 3840 * 3)
    gamma0_inverse = [None] * 32
    for spin, (target, sign) in enumerate(gate.G[0]):
        gamma0_inverse[target] = (spin, sign)
    assert all(item is not None for item in gamma0_inverse)
    checked = 0
    first_mutation = None
    triples = list(itertools.combinations(range(1, 11), 3))
    for triple_number, triple in enumerate(triples):
        inverse_actions = []
        for position, vector in enumerate(triple):
            remainder = tuple(axis for axis in triple if axis != vector)
            reverse = [None] * 32
            for spin, (charge, sign) in enumerate(action(remainder + (0,))):
                reverse[charge] = (spin, sign)
            inverse_actions.append((vector, (-1 if position % 2 else 1)
                                    * gate.ETA[vector], reverse))
        for charge in range(32):
            output = 32 * triple_number + charge
            interior = {}
            for vector, sign, reverse in inverse_actions:
                spin, gamma_sign = reverse[charge]
                interior[32 * vector + spin] = sign * gamma_sign
            negative_old_gamma0 = {}
            for k in range(3):
                index = bf_indices[3 * output + k]
                coefficient = bf_values[3 * output + k]
                vector, spin = divmod(index, 32)
                source_spin, gamma_sign = gamma0_inverse[spin]
                key = 32 * vector + source_spin
                negative_old_gamma0[key] = (
                    negative_old_gamma0.get(key, 0) -
                    coefficient * gamma_sign)
            assert interior == negative_old_gamma0, (triple, charge)
            checked += len(interior)
            if first_mutation is None:
                mutation = dict(interior)
                key = next(iter(mutation))
                mutation[key] += 1
                first_mutation = mutation != negative_old_gamma0
    assert checked == 3840 * 3 and first_mutation
    report = {
        "schema": "direct-p04-w320-derivative-return-old-factor-v1",
        "passed": True,
        "spatial_outputs": 3840,
        "interior_sparse_cells_checked": checked,
        "identity": "R_interior(W) = -BF_old(Gamma_0 W) for every spatial A3 output at p=e0, on the full raw 352-dimensional vector-spinor domain.",
        "contraction_identity": "R_contraction(W)=C Gamma_A3 W_0=-(1/3)BF_old(j(W_0)), with j(s)_u=eta_u Gamma_u s. The second equality uses the separately pinned 122,880-cell BF_j identity.",
        "all_spatially_active_degree_one_W320_returns_factor_old_BF": True,
        "mutation_detected": first_mutation,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (OLD_COPY, Path(__file__))
        },
        "output_support_sha256": sha(SUPPORT),
        "scope": "Exact spatial old-three-form return factorization at p=e0. This does not establish full momentum covariance, source-map factorization, gauge homotopy, other outputs or off-shell closure.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked)


if __name__ == "__main__":
    main()
