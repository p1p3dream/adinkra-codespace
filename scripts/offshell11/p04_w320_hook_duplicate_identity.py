#!/usr/bin/env python3
"""Exact W320 hook-return factorization through the archived old gravitino."""
from __future__ import annotations

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from p04_aux429_projector import H
from p04_new_fermion1408_hook_fixed_rank import COORDS
from p04_new_fermion320_cross_slice import inclusion
from p04_new_fermion1408_hook429_probe_v2 import G

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
OUT = BASE / "new_fermion320_hook_duplicate_identity.json"


def main():
    inventory = json.loads((BASE / "new_fermion_rep_inventory.json").read_text())
    hook = next(x for x in inventory["rows"] if x["target"] == "hook2")
    assert hook["constant_Hom"]["S32"] == 0
    assert hook["constant_Hom"]["gamma_traceless_vector_spinor320"] == 1
    checks = 0
    for spinor in range(32):
        embedded = inclusion([int(s == spinor) for s in range(32)], G)
        for target in COORDS:
            value = sum(embedded[v][s] * H(*target, v, s).get(0, 0)
                        for v in range(11) for s in range(32))
            assert value == 0
            checks += 1
    assert checks == 32 * 605
    result = {
        "passed": True,
        "representation_identity": "F_old=V tensor S = W320 direct-sum j(S32), P320=I-jt/11",
        "hook_return_identity": "X_hook,charge composed with j = 0, hence X_hook,charge P320 Y = X_hook,charge Y for every old-F-valued source map Y",
        "B5_constant_Hom_S32_to_hook429": 0,
        "B5_constant_Hom_W320_to_hook429": 1,
        "reference_charge_zero_X_hook_j_exact_zero_cells": checks,
        "consequence": "Adding W320 copies with the canonical hook return changes only coefficients in the existing old-F-to-hook operator span. It may alter equations independently when old laws are frozen, but is not a new representation-distinct hook channel or by itself a splitting witness.",
        "scope": "Exact operator-side factorization for hook429 targets. It does not show the full old-fermion plus W320 block splits or is contractible, because other Q maps are unknown.",
        "input_sha256": {str((BASE / "new_fermion_rep_inventory.json").relative_to(ROOT)):
                         hashlib.sha256((BASE / "new_fermion_rep_inventory.json").read_bytes()).hexdigest()},
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(checks)


if __name__ == "__main__":
    main()
