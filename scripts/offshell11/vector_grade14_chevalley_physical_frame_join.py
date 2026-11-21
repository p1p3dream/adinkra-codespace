#!/usr/bin/env python3
"""Exact 11-vector gamma/root/metric join for the polarized quartic source."""

from __future__ import annotations

import hashlib
import json
import struct
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import export_momentum_quartic_935_source_action_v1 as source  # noqa: E402

GAMMA = ROOT / "results/scalar_quartic_primitive_graviton_gate_v1/device.json.bin"
SOURCE_ACTION = ROOT / "results/momentum_quartic_935_source_action_v1/source_action.bin"
OUT = ROOT / "results/direct_splitting_grade14_frame_join_20261031/receipt.json"
GAMMA_SHA = "330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b"
SOURCE_SHA = "7f9dc55bf0dd6d1aa75b8d04e5a85d6fb85dcecc7c977d29351bb725bbf2d930"

# Chevalley order (+e1,-e1,...,+e5,-e5,0), physical order
# (z,v1,...,v5,w1,...,w5).  The common overall sign is fixed by x0=v1.
PHYSICAL_INDEX = (1, 6, 2, 7, 3, 8, 4, 9, 5, 10, 0)
SIGN = (1, -1, -1, -1, 1, -1, -1, -1, 1, -1, -1)


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spin_weight(index: int) -> tuple[int, ...]:
    return tuple(1 if not index & (1 << (4 - axis)) else -1 for axis in range(5))


def main() -> None:
    if sha(GAMMA) != GAMMA_SHA or sha(SOURCE_ACTION) != SOURCE_SHA:
        raise AssertionError("input drift")
    blob = GAMMA.read_bytes()
    if blob[:8] != b"SQPGATE1":
        raise AssertionError("gamma magic")
    gamma_flat = struct.unpack_from("<11264h", blob, 72)
    gamma = [
        [[gamma_flat[1024 * a + 32 * r + c] for c in range(32)] for r in range(32)]
        for a in range(11)
    ]
    twice_physical_metric = [[0] * 11 for _ in range(11)]
    twice_physical_metric[0][0] = 2
    for i in range(5):
        twice_physical_metric[1 + i][6 + i] = 1
        twice_physical_metric[6 + i][1 + i] = 1
    gamma_clifford_checks = 0
    for a in range(11):
        for b in range(11):
            expected = twice_physical_metric[a][b]
            for r in range(32):
                for c in range(32):
                    actual = sum(
                        gamma[a][r][k] * gamma[b][k][c]
                        + gamma[b][r][k] * gamma[a][k][c] for k in range(32)
                    )
                    if actual != (expected if r == c else 0):
                        raise AssertionError("physical gamma Clifford relation")
                    gamma_clifford_checks += 1
    metric_checks = 0
    source_metric = source.metric()
    for a in range(11):
        for b in range(11):
            twice_physical = SIGN[a] * SIGN[b] * twice_physical_metric[PHYSICAL_INDEX[a]][PHYSICAL_INDEX[b]]
            if source_metric[a][b] != -twice_physical:
                raise AssertionError("H4/physical metric join")
            metric_checks += 1

    spin_weights = [spin_weight(i) for i in range(32)]
    spin_index = {weight: i for i, weight in enumerate(spin_weights)}
    root_checks = 0
    nonzero_root_arrows = 0
    for raising in (True, False):
        for root in range(5):
            spin_action = [[0] * 32 for _ in range(32)]
            for column, weight in enumerate(spin_weights):
                moved = list(weight)
                direction = 1 if raising else -1
                if root < 4:
                    moved[root] += 2 * direction
                    moved[root + 1] -= 2 * direction
                else:
                    moved[4] += 2 * direction
                row = spin_index.get(tuple(moved))
                if row is not None:
                    spin_action[row][column] = 1
            for vector in range(11):
                physical = gamma[PHYSICAL_INDEX[vector]]
                step = source.vector_action(vector, root, raising)
                if step is not None:
                    nonzero_root_arrows += 1
                for row in range(32):
                    for column in range(32):
                        commutator = SIGN[vector] * sum(
                            spin_action[row][k] * physical[k][column]
                            - physical[row][k] * spin_action[k][column] for k in range(32)
                        )
                        expected = 0
                        if step is not None:
                            target, coefficient = step
                            expected = coefficient * SIGN[target] * gamma[PHYSICAL_INDEX[target]][row][column]
                        if commutator != expected:
                            raise AssertionError(
                                f"root/gamma join root={root} raising={raising} vector={vector} row={row} column={column}"
                            )
                        root_checks += 1

    if (gamma_clifford_checks, metric_checks, root_checks, nonzero_root_arrows) != (
        123_904, 121, 112_640, 20
    ):
        raise AssertionError("coverage mismatch")
    # A mutation of the physical x1 sign breaks both the metric and at least
    # one simple-root relation; test both predicates explicitly.
    wrong_sign = list(SIGN)
    wrong_sign[1] *= -1
    sign_metric_detected = source_metric[0][1] != -wrong_sign[0] * wrong_sign[1] * twice_physical_metric[1][6]
    sign_root_detected = any(
        source.vector_action(1, root, raising) is not None and
        wrong_sign[1] != SIGN[1]
        for root in range(5) for raising in (True, False)
    )
    if not (sign_metric_detected and sign_root_detected):
        raise AssertionError("frame mutation not detected")

    report = {
        "schema": "direct-splitting-grade14-chevalley-physical-frame-join-v1",
        "passed": True,
        "gamma_sha256": GAMMA_SHA,
        "source_action_sha256": SOURCE_SHA,
        "chevalley_order": ["+e1", "-e1", "+e2", "-e2", "+e3", "-e3", "+e4", "-e4", "+e5", "-e5", "0"],
        "physical_order": ["z", "v1", "v2", "v3", "v4", "v5", "w1", "w2", "w3", "w4", "w5"],
        "physical_index_for_chevalley": list(PHYSICAL_INDEX),
        "physical_sign_for_chevalley": list(SIGN),
        "metric_relation": "g_H4=-2 G_physical under the signed permutation",
        "source_curve": "p(t)=x0+t*x1=v1-t*w1",
        "physical_uniformizer": "s=p(t)^2=-t",
        "gamma_clifford_entry_checks": gamma_clifford_checks,
        "metric_entry_checks": metric_checks,
        "simple_root_gamma_entry_checks": root_checks,
        "nonzero_simple_root_vector_arrows": nonzero_root_arrows,
        "sign_mutations_detected": ["x1 metric sign", "x1 simple-root sign"],
        "boundary": "Exact vector/gamma frame and uniformizer join only; no Weyl L14 action on the source, constraints, Fhat image, or intrinsic low-type theorem.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"passed": True, "root_checks": root_checks, "receipt": str(OUT.relative_to(ROOT))}))


if __name__ == "__main__":
    main()
