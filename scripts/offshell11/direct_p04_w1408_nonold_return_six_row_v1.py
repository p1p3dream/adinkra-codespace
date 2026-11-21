#!/usr/bin/env python3
"""Six-row witness that the W1408 constant A3 return escapes old BF."""

import hashlib
import itertools
import json
from array import array
from fractions import Fraction
from pathlib import Path

from direct_p04_w1408_a3_return_inventory_v1 import action
from p04_new_fermion1408_hook429_probe_v2 import projector

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_p04_form23_two_arrow_commutant_20261101"
SUPPORT = Path("/tmp/p04_global_full_v1.outputs.bin")
OLD_COPY = BASE / "w320_s32_old_copy_identity_v1.json"
INVENTORY = BASE / "w1408_a3_return_inventory_v1.json"
OUT = BASE / "w1408_nonold_return_six_row_v1.json"
DUAL = ((2065, 1), (40, 1), (15, -1),
        (73, -1), (1174, 1), (265, 1))
WITNESS = (1, 2, 17)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    assert not OUT.exists()
    old_copy = json.loads(OLD_COPY.read_text())
    inventory = json.loads(INVENTORY.read_text())
    assert old_copy["passed"] and inventory["passed"]
    assert old_copy["old_spatial_A3_BF_exact_rank"] == 320
    with SUPPORT.open("rb") as stream:
        bf_indices = array("h")
        bf_indices.fromfile(stream, 3840 * 3)
        bf_values = array("b")
        bf_values.fromfile(stream, 3840 * 3)
    triples = list(itertools.combinations(range(1, 11), 3))
    image = projector({WITNESS: 1})
    assert len(image) == 55
    bf_dual = [0] * 352
    rows = []
    nonold = Fraction(0)
    for output, weight in DUAL:
        triple = triples[output // 32]
        charge = output % 32
        bf = []
        for k in range(3):
            index = bf_indices[3 * output + k]
            value = bf_values[3 * output + k]
            bf_dual[index] += weight * value
            bf.append([index, value])
        w1408 = Fraction(0)
        for (a, b, spin), value in image.items():
            if a in triple or b in triple:
                continue
            target, sign = action((a, b) + triple)[spin]
            if target == charge:
                w1408 += value * sign
        nonold += weight * w1408
        rows.append({"output": output, "triple": list(triple),
                     "charge": charge, "weight": weight,
                     "old_BF_support": bf,
                     "W1408_constant_return": str(w1408)})
    assert all(value == 0 for value in bf_dual)
    assert nonold == 1
    bf_mutation_detected = bf_dual[bf_indices[3 * DUAL[0][0]]] + DUAL[0][1] != 0
    w1408_mutation_detected = nonold + DUAL[0][1] != nonold
    assert bf_mutation_detected and w1408_mutation_detected
    report = {
        "schema": "direct-p04-w1408-nonold-return-six-row-v1",
        "passed": True,
        "old_BF_spatial_exact_rank": 320,
        "old_BF_dual_zero_coordinates": 352,
        "W1408_projected_input": list(WITNESS),
        "W1408_projected_support": len(image),
        "six_row_dual": rows,
        "W1408_dual_response": str(nonold),
        "combined_old_BF_W1408_exact_rank_lower_bound": 321,
        "one_BF_cell_mutation_detected": bf_mutation_detected,
        "one_W1408_cell_mutation_detected": w1408_mutation_detected,
        "input_sha256": {str(path.relative_to(ROOT)): sha(path)
                         for path in (OLD_COPY, INVENTORY, Path(__file__))},
        "output_support_sha256": sha(SUPPORT),
        "scope": "One exact W1408 constant-return vector outside the old-gravitino BF image on spatial A3 at p=e0. This is an output-channel witness, not a source-map construction, splitting projector or off-shell multiplet.",
    }
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(sha(OUT), nonold, len(image))


if __name__ == "__main__":
    main()
