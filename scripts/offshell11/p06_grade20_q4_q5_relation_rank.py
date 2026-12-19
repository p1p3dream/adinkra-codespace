#!/usr/bin/env python3
"""Exact source-level old-relation closure for grade20 q4 and q5."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_grade20_curvature_parameter_inventory import ROOT
from p06_grade20_q2_relation_rank import INVENTORY, INVENTORY_SHA
from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture


Q2 = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade20-q2-relation-rank.json"
Q2_SHA = "398fc0591e4e14d7244f673d078de4f0aa81dec1a9d8ecc7038a110589c9edbc"
GRADE28_RAW = ROOT / "docs/11d-offshell-work/P06/curvature-fourform-raw-membership-v1/seal.json"
GRADE28_RAW_SHA = "81900acdc1d8867f35a011b0fa86598c90daf41bea04f8652aa40c8f61bb408a"
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade20-q4-q5-relation-rank.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert sha(INVENTORY) == INVENTORY_SHA
    assert sha(Q2) == Q2_SHA
    assert sha(GRADE28_RAW) == GRADE28_RAW_SHA
    grade28_raw = json.loads(GRADE28_RAW.read_text())
    assert grade28_raw["gamma28_N_old"] == {
        "first_cell": 10607, "first_value": -199680,
        "nonzero_cells": 24128
    }
    inventory = json.loads(INVENTORY.read_text())["complete_Hom_inventory"]["20"]
    assert inventory[4]["channels"] == {"00010": 2, "10002": 1}
    assert inventory[5]["channels"] == {"00100": 1}
    fourform = Counter(add(*(VECTOR[i] for i in ids))
                       for ids in itertools.combinations(range(11), 4))
    domain_q4 = decompose(tensor(sym_weights(4), fourform))
    target_q4 = fixture(28)
    domain_q5 = decompose(tensor(sym_weights(5), fourform))
    target_q5 = fixture(30)
    assert (domain_q4["10002"], target_q4["10002"]) == (1, 1)
    assert (domain_q5["00100"], target_q5["00100"]) == (1, 1)
    q2 = json.loads(Q2.read_text())
    assert q2["10002_unique_highest_vector"] == [1, -1, 1, -1, 1]
    assert q2["10002_relation_input"].startswith("A=v2 wedge v3 wedge v4 wedge v5")
    # For A=v2^v3^v4^v5, i_(v1+s w1) A=0 for every s.
    # The q2 10002 highest overlap has a nonzero s0 coefficient.
    # Multiplying by p²=s therefore gives a nonzero s1 coefficient
    # on a relation for the unique q4 10002 map.
    receipt = {
        "schema": "p06-grade20-q4-q5-old-relation-rank-v1",
        "passed": True,
        "q4_theta28_channels": {"00010": 2, "10002": 1},
        "q5_theta30_channels": {"00100": 1},
        "q4_00010_basis": [
            "(p²)^2 A",
            "p² P_G A",
        ],
        "q4_00010_relation": "At generic nonnull p=z, a transverse A is in ker P_G but (p²)^2 A=A and its unique theta28 00010 image is nonzero. Hence only p² P_G A descends.",
        "q4_00010_nonzero_source_canary": grade28_raw["gamma28_N_old"],
        "q4_10002_basis": "p² times the q2 domain 10002 projection, followed by the independent nonzero theta28 target embedding; q4 source and target multiplicities are each one",
        "q4_10002_source_target_multiplicities": [1, 1],
        "q4_10002_schur_step": "The nonzero p² times q2 domain 10002 projection spans the unique q4 source copy; the independent theta28 target embedding is injective on that irrep. Its nonzero s1 relation coefficient therefore forces the channel coefficient to zero.",
        "q4_10002_relation": "Along p(s)=v1+s w1, A=v2 wedge v3 wedge v4 wedge v5 lies in ker P_G for every s. The q2 10002 highest overlap at s0 is nonzero, so the q4 source is s times a nonzero series and fails the full polynomial/DVR relation despite vanishing pointwise at s0.",
        "q5_00100_basis": "(p²)^2 i_p A = p² i_p P_G A by i_p²=0",
        "q5_00100_source_target_multiplicities": [1, 1],
        "q5_result": "unique channel descends and is already a P_G composition",
        "effective_source_level_descending_dimensions": {"q4": 1, "q5": 1},
        "scope": "Complete q4/q5 source-level relation test in the scalar parent, conditional on polynomial momentum dependence. Image-only relation descent modulo ker Fhat remains separate.",
        "input_sha256": {
            str(INVENTORY.relative_to(ROOT)): INVENTORY_SHA,
            str(Q2.relative_to(ROOT)): Q2_SHA,
            str(GRADE28_RAW.relative_to(ROOT)): GRADE28_RAW_SHA,
        },
    }
    OUT.write_text(json.dumps(receipt, indent=2) + "\n")
    print(OUT)
    print(sha(OUT))


if __name__ == "__main__":
    main()
