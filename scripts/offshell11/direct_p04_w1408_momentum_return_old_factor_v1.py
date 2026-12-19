#!/usr/bin/env python3
"""Exact old-BF factorization of the W1408 momentum-contraction return."""

import hashlib
import itertools
import json
from array import array
from pathlib import Path

from direct_p04_w1408_a3_return_inventory_v1 import action
from p04_new_fermion1408_hook429_probe_v2 import ETA

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
OLD_COPY = BASE / "w320_s32_old_copy_identity_v1.json"
OUT = BASE / "w1408_momentum_return_old_factor_v1.json"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    assert not OUT.exists()
    old_copy = json.loads(OLD_COPY.read_text())
    assert old_copy["passed"]
    with SUPPORT.open("rb") as stream:
        bf_indices = array("h")
        bf_indices.fromfile(stream, 3840 * 3)
        bf_values = array("b")
        bf_values.fromfile(stream, 3840 * 3)
    checked = 0
    for triple_number, triple in enumerate(
            itertools.combinations(range(1, 11), 3)):
        inverse = []
        for position, axis in enumerate(triple):
            remainder = tuple(x for x in triple if x != axis)
            reverse = [None] * 32
            for spin, (charge, sign) in enumerate(action(remainder)):
                reverse[charge] = (spin, sign)
            inverse.append((axis, (-1 if position % 2 else 1) *
                            ETA[0] * ETA[axis], reverse))
        for charge in range(32):
            output = 32 * triple_number + charge
            momentum = {}
            for axis, sign, reverse in inverse:
                spin, gamma_sign = reverse[charge]
                momentum[axis, spin] = sign * gamma_sign
            old = {}
            for k in range(3):
                index = bf_indices[3 * output + k]
                axis, spin = divmod(index, 32)
                old[axis, spin] = bf_values[3 * output + k]
            assert momentum == old, (triple, charge)
            checked += len(old)
    assert checked == 11520
    report = {
        "schema": "direct-p04-w1408-momentum-return-old-factor-v1",
        "passed": True,
        "spatial_outputs": 3840,
        "sparse_cells_checked": checked,
        "identity": "R_momentum_contraction(W)=BF_old(y), y_u=W_(0,u) for spatial u, on the full raw twoform-spinor domain at p=e0.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (OLD_COPY, Path(__file__))},
        "output_support_sha256": sha(SUPPORT),
        "scope": "Spatial old-three-form return factorization at p=e0. This gives zero W1408/old-BF quotient for the momentum-contraction derivative channel, independent of source maps.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked)


if __name__ == "__main__":
    main()
