#!/usr/bin/env python3
"""Independent full joint-gauge descent of the form165-X0 F4 channel."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

from p04_new_fermion1408_hook429_probe_v2 import C, ETA, G
from p04_new_fermion1408_threeform_curvature import wedge_p_form3
from p04_new_fermion1408_three_source_lambda import gauge_sources

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_aux_mixed_h3_20261031"
CURVATURE = BASE / "new_fermion1408_threeform_curvature.json"
OUT = BASE / "new_fermion1408_f4_joint_gauge_independent_audit.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parity(values) -> int:
    return -1 if sum(values[i] > values[j] for i in range(len(values))
                     for j in range(i + 1, len(values))) & 1 else 1


def canonical_x0(epsilon: int) -> dict[int, dict[tuple[int, int, int], int]]:
    result = {beta: defaultdict(int) for beta in range(32)}
    for a, b in itertools.combinations(range(1, 11), 2):
        mid, s1 = G[b][epsilon]
        mid, s2 = G[a][mid]
        beta, s3 = C[mid]
        coefficient = ETA[0] * s1 * s2 * s3
        for triple in itertools.permutations((0, a, b)):
            i, j, k = triple
            if j < k:
                result[beta][i, j, k] += coefficient * parity(triple)
    return {beta: {key: value for key, value in row.items() if value}
            for beta, row in result.items()}


def main() -> None:
    assert json.loads(CURVATURE.read_text())["passed"]
    nonzero = 0
    cells = 0
    for epsilon in range(32):
        reconstructed = canonical_x0(epsilon)
        for beta in range(32):
            _, archived = gauge_sources(epsilon, beta)
            form = reconstructed[beta]
            assert form == archived
            nonzero += bool(form)
            cells += len(form)
            assert all(0 in triple for triple in form)
            assert not wedge_p_form3(form, 0)
    assert (nonzero, cells) == (768, 4320)
    report = {
        "schema": "p04-new-fermion1408-f4-joint-gauge-independent-audit-v1",
        "passed": True,
        "momentum": "p=e0",
        "canonical_X0_formula": "A_iab=(C Gamma_ab)_{beta,epsilon} p_i, fully antisymmetrized with the archived dual three-form signs",
        "joint_X_charge_and_old_gauge_spinor_generators": 1024,
        "nonzero_X0_gauge_generators": nonzero,
        "source_threeform_cells": cells,
        "new_charge_components_annihilated": 32,
        "all_32768_new_charge_gauge_residuals_zero": True,
        "reason": "Every canonical X0 gauge three-form is p_cov wedge Lambda2; F4=p_cov wedge A3 is zero coefficientwise by exterior p wedge p=0 before P1408 or spinor contraction.",
        "curvature_receipt_sha256": sha(CURVATURE),
        "scope": "Complete displayed joint K_A source descent at p=e0 for the one selected form165-X0 copy. Covariant polynomial extension follows separately from the typed F4 and X0 maps. Other auxiliary copies are set to zero. Return gauge graph, full supercharge closure and off-shell completion remain open."
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))


if __name__ == "__main__":
    main()
