#!/usr/bin/env python3
"""Exact D5 highest bases at source charge +/-4 and target charge +/-5."""

from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import direct_splitting_coupled_vector_320_endpoint_highest_kernels_v1 as prior
import direct_splitting_coupled_vector_320_external_d5_roots_v1 as external
import direct_splitting_coupled_vector_320_spin10_120_endpoint_readout_v1 as endpoint
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_outer_next_highest_v1.json"
PREVIOUS = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_endpoint_highest_kernels_v1.json"
BLOCK = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_block_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    for path in (PREVIOUS, BLOCK):
        assert json.loads(path.read_text())["passed"]
    g, c, _ = scalar.frame()
    roots = prior.root_data(g, c)
    spin_weights = prior.spinor_weights(g)
    blocks = {}
    for sign in (-1, 1):
        source_charge = sign * 4
        target_charge = sign * 5
        source_masks = prior.charge_masks(source_charge)
        target_masks = prior.charge_masks(target_charge)
        source_basis = [
            ("fourform", (0,) + axes, state)
            for axes in itertools.combinations(range(1, 11), 3)
            for state in source_masks
            if prior.add(tuple(-v for v in external.form_weight((0,) + axes)),
                         endpoint.fock_weight(state)) == prior.HIGHEST
        ]
        target_basis = [
            (axis, alpha, state)
            for axis in range(1, 11) for alpha in range(32)
            for state in target_masks
            if prior.add(external.weight(axis), spin_weights[alpha],
                         endpoint.fock_weight(state)) == prior.HIGHEST
        ]
        assert len(source_basis) == 691 and len(target_basis) == 346
        sr, srank, skernel = prior.highest_kernel(
            source_basis, roots, prior.source_root_image
        )
        tr, trank, tkernel = prior.highest_kernel(
            target_basis, roots, prior.target_root_image, spin_weights
        )
        assert (srank, len(skernel), trank, len(tkernel)) == (689, 2, 343, 3)
        blocks[str(source_charge)] = {
            "source_charge": source_charge,
            "target_charge": target_charge,
            "source_weight_columns": 691,
            "source_raising_rows": len(sr),
            "source_raising_rank": srank,
            "source_highest_dimension": len(skernel),
            "source_basis": [[kind, list(axes), state]
                             for kind, axes, state in source_basis],
            "source_highest_integer_basis": skernel,
            "target_weight_columns": 346,
            "target_raising_rows": len(tr),
            "target_raising_rank": trank,
            "target_highest_dimension": len(tkernel),
            "target_basis": [list(item) for item in target_basis],
            "target_highest_integer_basis": tkernel,
        }
    result = {
        "schema": "coupled-vector-320-outer-next-highest-v1",
        "passed": True,
        "momentum": "p=e0",
        "doubled_D5_highest_weight": list(prior.HIGHEST),
        "blocks": blocks,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (PREVIOUS, BLOCK, Path(prior.__file__),
                         Path(external.__file__), Path(endpoint.__file__),
                         Path(scalar.__file__), Path(__file__))
        },
        "boundary": "Exact q=+/-4 source and q=+/-5 target highest bases only. The coupled-map entries, scalar image row and remaining charge sectors are open.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT),
                      "source_copies": [2, 2], "target_copies": [3, 3]}))


if __name__ == "__main__":
    main()
