#!/usr/bin/env python3
"""Bind the spatial old-gauge rank of W1408 pair relations."""

import hashlib
import json
from pathlib import Path

from direct_p04_w1408_old_overlap_gauge_selected_v1 import nullspace

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
RANK = BASE / "w1408_pair_relation_gauge_rank_v1.json"
HOLDOUT = BASE / "w1408_pair_form2_copy1_gauge_holdout_v1.json"
CYCLIC = BASE / "old_a3_spatial_output_cyclicity_v1.json"
SOURCE = BASE / "w1408_raw_source_covariance_v1.json"
RETURN = BASE / "w1408_a3_return_covariance_v1.json"
OUT = BASE / "w1408_pair_relation_spatial_gauge_binder_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    assert not OUT.exists()
    paths = (RANK, HOLDOUT, CYCLIC, SOURCE, RETURN)
    rank, holdout, cyclic, source, returned = [
        json.loads(path.read_text()) for path in paths]
    assert all(item["passed"] for item in
               (rank, holdout, cyclic, source, returned))
    assert rank["selected_old_gauge_charge_triples_checked"] == 32768
    assert rank["exact_selected_gauge_rank"] == 5
    assert cyclic["seed_triple"] == [3, 4, 5]
    assert cyclic["seed_spinor"] == 0
    assert holdout["exact_output_cells_checked"] == 768
    assert holdout["first_failure"] is None
    pivots, kernel = nullspace(
        [item["row_scaled_180"] for item in rank["selected_witnesses"]], 6)
    assert pivots == [0, 2, 3, 4, 5]
    assert kernel == [[0, 1, 0, 0, 0, 0]]
    assert rank["pair_relation_columns"][1] == ["form2", 1]
    report = {
        "schema": "direct-p04-w1408-pair-relation-spatial-gauge-binder-v1",
        "passed": True,
        "six_pair_relation_columns": rank["pair_relation_columns"],
        "exact_spatial_old_gauge_rank": 5,
        "unique_spatial_gauge_null_relation": ["form2", 1],
        "full_gauge_input_basis_size": 32768,
        "spatial_output_dimension": 3840,
        "holdout_cells": 768,
        "proof": "At p=e0, the old auxiliary gauge image is the span of X_beta K_psi(e0) epsilon over all 32 x 32 charge and gauge-spinor basis pairs, hence is invariant under the stabilizer Spin(10). Each tested W1408 source is a Clifford/metric tensor contraction followed by the equivariant gamma-trace projector; each return is a Clifford/metric contraction. Their difference is therefore Spin(10)-equivariant. The complete 32768-input seed-row scan has exact rank five, with kernel solely form2 copy1. The seed spatial A3 output row (3,4,5; charge0) is cyclic under Spin(10), so zero on the entire invariant input subspace at that row implies zero at all 3840 spatial output rows. The five-row exact minor gives the matching lower bound for the full output map. The independent 768-cell holdout checks the direct return formulas away from the seed row.",
        "scope": "Complete spatial old-A3 gauge-image rank of the six W1408 pair-gamma-minus-matched-degree-one quotient relations at p=e0, using typed covariance and cyclicity to propagate the exact all-input seed-row result. This does not prove new-fermion gauge descent, old-A3 reverse repair, other transformation arrows, full momentum-polynomial covariance, or irreducibility. Other field paths may cancel a nonzero pair-relation gauge image.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (*paths, Path(__file__))},
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), report["exact_spatial_old_gauge_rank"])


if __name__ == "__main__":
    main()
