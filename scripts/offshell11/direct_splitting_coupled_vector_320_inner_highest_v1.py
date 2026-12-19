#!/usr/bin/env python3
"""Exact remaining D5 highest source lines at charges -2, 0, and +2."""

from __future__ import annotations

import hashlib
import itertools
import json
from collections import defaultdict
from pathlib import Path

import direct_splitting_coupled_vector_320_endpoint_highest_kernels_v1 as prior
import direct_splitting_coupled_vector_320_external_d5_roots_v1 as external
import direct_splitting_coupled_vector_320_spin10_120_endpoint_readout_v1 as endpoint
import direct_splitting_fourform330_scalar_gate as scalar

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_inner_highest_v1.json"
OUTER = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_outer_next_highest_v1.json"
BLOCK = ROOT / "results/direct_splitting_fourform330_d1_20261031/coupled_vector_320_spin10_120_block_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_basis(q):
    by_weight = defaultdict(list)
    for state in prior.charge_masks(q):
        by_weight[endpoint.fock_weight(state)].append(state)
    result = []
    if q:
        result.extend(("vector0", (), state)
                      for state in by_weight[prior.HIGHEST])
        forms = itertools.combinations(range(1, 11), 4)
    else:
        forms = ((0,) + axes for axes in
                 itertools.combinations(range(1, 11), 3))
    for axes in forms:
        for state in by_weight[prior.add(prior.HIGHEST,
                                         external.form_weight(axes))]:
            result.append(("fourform", axes, state))
    return result


def main():
    assert not OUT.exists()
    for path in (OUTER, BLOCK):
        assert json.loads(path.read_text())["passed"]
    g, c, _ = scalar.frame()
    roots = prior.root_data(g, c)
    blocks = {}
    for q in (-2, 0, 2):
        basis = source_basis(q)
        assert len(basis) == (3631 if q == 0 else 3998)
        rows, rank, kernel = prior.highest_kernel(
            basis, roots, prior.source_root_image
        )
        assert rank == len(basis) - 1 and len(kernel) == 1
        blocks[str(q)] = {
            "source_charge": q,
            "source_weight_columns": len(basis),
            "source_raising_rows": len(rows),
            "source_raising_rank": rank,
            "source_highest_dimension": 1,
            "source_basis": [[kind, list(axes), state]
                             for kind, axes, state in basis],
            "source_highest_integer_basis": kernel,
            "source_highest_support": sum(value != 0 for value in kernel[0]),
        }
        print(json.dumps({"charge": q, "weight_columns": len(basis),
                          "highest_support": blocks[str(q)]["source_highest_support"]}),
              flush=True)
    result = {
        "schema": "coupled-vector-320-inner-highest-v1",
        "passed": True,
        "doubled_D5_highest_weight": list(prior.HIGHEST),
        "blocks": blocks,
        "input_sha256": {
            str(path.relative_to(ROOT)): sha(path)
            for path in (OUTER, BLOCK, Path(prior.__file__),
                         Path(external.__file__), Path(endpoint.__file__),
                         Path(scalar.__file__), Path(__file__))
        },
        "boundary": "Completes the 15 source highest lines by charge. Does not compute the coupled 14-by-15 matrix, scalar image row or generic support.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)),
                      "sha256": sha(OUT), "source_copies": 3}))


if __name__ == "__main__":
    main()
