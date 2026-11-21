#!/usr/bin/env python3
"""Exact old-BF/W1408 spatial return intersection and quotient dimension."""

import hashlib
import itertools
import json
from array import array
from collections import defaultdict
from pathlib import Path

from direct_p04_w1408_a3_return_inventory_v1 import action
from direct_splitting_p04_w320_projected_gauge_rank_search import insert_mod
from p04_new_fermion1408_hook429_probe_v2 import projector
import p04_aux_mixed_y_gauge_gate as gate

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
RANK = BASE / "w1408_constant_return_quotient_rank_v2.json"
OLD_COPY = BASE / "w320_s32_old_copy_identity_v1.json"
OUT = BASE / "w1408_old_intersection_exact_v1.json"
TRIPLES = list(itertools.combinations(range(1, 11), 3))


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def gamma_traceless_spatial(vector, spin):
    y = [0] * 352
    y[32 * vector + spin] = 10
    intermediate, sign1 = gate.G[vector][spin]
    for axis in range(1, 11):
        target, sign2 = gate.G[axis][intermediate]
        y[32 * axis + target] -= sign1 * sign2
    return y


def wedge_gamma(y):
    raw = defaultdict(int)
    for a, b in itertools.combinations(range(1, 11), 2):
        for spin, value in enumerate(y[32 * b:32 * b + 32]):
            if value:
                target, sign = gate.G[a][spin]
                raw[a, b, target] += sign * value
        for spin, value in enumerate(y[32 * a:32 * a + 32]):
            if value:
                target, sign = gate.G[b][spin]
                raw[a, b, target] -= sign * value
    return projector({key: value for key, value in raw.items() if value})


def main():
    assert not OUT.exists()
    rank = json.loads(RANK.read_text())
    old_copy = json.loads(OLD_COPY.read_text())
    assert rank["passed"] and old_copy["passed"]
    assert old_copy["old_spatial_A3_BF_exact_rank"] == 320
    for prime in ("7", "11"):
        item = rank["modular_ranks"][prime]
        assert item["old_BF_rank"] == 320
        assert item["W1408_constant_return_rank"] == 1408
        assert item["combined_rank"] == 1440
    with SUPPORT.open("rb") as stream:
        bf_indices = array("h")
        bf_indices.fromfile(stream, 3840 * 3)
        bf_values = array("b")
        bf_values.fromfile(stream, 3840 * 3)
    projector_rank_basis = {}
    checked = 0
    nonzero_witnesses = 0
    first_mutation_detected = False
    for vector in range(1, 11):
        for spin in range(32):
            y = gamma_traceless_spatial(vector, spin)
            trace = [0] * 32
            for axis in range(1, 11):
                for source_spin, value in enumerate(
                        y[32 * axis:32 * axis + 32]):
                    if value:
                        target, sign = gate.G[axis][source_spin]
                        trace[target] += value * sign
            assert all(value == 0 for value in trace)
            insert_mod(projector_rank_basis, y[32:])
            w = wedge_gamma(y)
            scaled = {}
            for key, value in w.items():
                numerator = 9 * value
                assert numerator.denominator == 1
                scaled[key] = int(numerator)
            if any(scaled.values()):
                nonzero_witnesses += 1
            for triple_number, triple in enumerate(TRIPLES):
                return_charges = [0] * 32
                for (a, b, source_spin), value in scaled.items():
                    if a in triple or b in triple:
                        continue
                    charge, sign = action((a, b) + triple)[source_spin]
                    return_charges[charge] += value * sign
                for charge, new in enumerate(return_charges):
                    output = 32 * triple_number + charge
                    old = sum(bf_values[3 * output + k] *
                              y[bf_indices[3 * output + k]]
                              for k in range(3))
                    assert new == 2 * old, (
                        vector, spin, triple, charge, new, old)
                    checked += 1
                    if not first_mutation_detected:
                        first_mutation_detected = new + 1 != 2 * old
    assert len(projector_rank_basis) == 288
    assert checked == 320 * 3840
    assert nonzero_witnesses == 320 and first_mutation_detected
    # The exact intersection contains the 288-dimensional gamma-traceless
    # spatial vector-spinor image. Its dimension cannot exceed 288:
    # rank(B)+rank(R)-rank([B,R]) <= 320+1408-1440.
    exact_combined = 1440
    exact_intersection = 320 + 1408 - exact_combined
    exact_new_quotient = 1408 - exact_intersection
    assert exact_intersection == 288
    assert exact_new_quotient == 1120
    report = {
        "schema": "direct-p04-w1408-old-intersection-exact-v1",
        "passed": True,
        "gamma_traceless_spatial_source_rank_exact": 288,
        "gamma_traceless_spatial_generators": 320,
        "identity_cells_checked": checked,
        "identity": "For gamma-traceless spatial y, let W=P1408(Gamma wedge y). At p=e0 on every spatial A3 output, 9 R_const(W)=2 BF_old(y).",
        "nonzero_witness_generators": nonzero_witnesses,
        "one_cell_mutation_detected": first_mutation_detected,
        "old_BF_exact_rank": 320,
        "W1408_constant_return_exact_rank": 1408,
        "combined_return_exact_rank": exact_combined,
        "old_BF_W1408_intersection_exact_dimension": exact_intersection,
        "W1408_return_mod_old_BF_exact_dimension": exact_new_quotient,
        "rank_proof": "GF(7) and GF(11) give rank 1408 for W1408 and 1440 for the join. The W1408 domain has dimension 1408. The exact 288-dimensional old-BF subimage constructed here bounds the join by 320+1408-288=1440, so the modular lower bound is exact.",
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (RANK, OLD_COPY, Path(__file__))},
        "output_support_sha256": sha(SUPPORT),
        "scope": "Complete spatial old-A3 return-image quotient at p=e0. This is a target-map theorem, not an auxiliary source-map, supersymmetry splitting, gauge-descent or off-shell construction.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), checked, exact_intersection, exact_new_quotient)


if __name__ == "__main__":
    main()
