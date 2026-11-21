#!/usr/bin/env python3
"""Independent exact raising and physical-pivot audit of theta11 j5/type128."""

import hashlib
import itertools
import json
import struct
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import direct_splitting_fourform330_d1_320_theta4_image as image
import direct_splitting_fourform330_scalar_gate as scalar
import vector_grade14_transverse_scalar_coordinate_charge_dual as charge

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "theta11_target_highest_fast_j5_128.json"
MATRIX = BASE / "theta11_target_sparse_j5_128.bin"
PIVOTS = BASE / "theta11_pair_j5_128.json"
PHASE = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-grade24-h3-type768-highest.json"
CPP = ROOT / "scripts/offshell11/direct_splitting_j5_16_exact_basis_independent_v1.cpp"
OUT = BASE / "theta11_j5_128_exact_basis_independent_audit_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spin_weight(i):
    return tuple(1 - 2 * ((i >> (3-a)) & 1) for a in range(4))


def parity(items):
    return -1 if sum(items[i] > items[j] for i in range(len(items)) for j in range(i+1, len(items))) & 1 else 1


def main():
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    pivots = json.loads(PIVOTS.read_text())
    assert source["passed"] and pivots["passed"] and source["multiplicity"] == 65
    with open(MATRIX, "rb") as f:
        assert f.read(8) == b"B4KERN01"
        version, width, rows, nonzero = struct.unpack("<IIIQ", f.read(20))
    assert (version, width, rows, nonzero) == (1, 104875, 236696, 902034)
    active_by_weight = defaultdict(list)
    for active in itertools.combinations(range(16), 6):
        weight = tuple(sum(spin_weight(i)[a] for i in active) for a in range(4))
        active_by_weight[weight].append(active)
    columns = []
    for radical in itertools.combinations(range(16), 5):
        weight = tuple(sum(spin_weight(i)[a] for i in radical) for a in range(4))
        need = tuple((3, 1, 1, 1)[a] - weight[a] for a in range(4))
        columns.extend((radical, active) for active in active_by_weight.get(need, ()))
    assert len(columns) == width
    col_index = {pair: i for i, pair in enumerate(columns)}
    assert len(col_index) == width
    with tempfile.TemporaryDirectory(prefix="theta11-j5-128-exact-") as tmp:
        temp = Path(tmp)
        binary = temp / "basis.bin"
        with binary.open("wb") as f:
            f.write(b"B4EXACT1")
            f.write(struct.pack("<II", 65, width))
            for vector in source["basis"]:
                dense = [0] * width
                for radical, active, coefficient in vector:
                    pos = col_index[tuple(radical), tuple(active)]
                    assert dense[pos] == 0
                    dense[pos] = coefficient
                assert sum(x != 0 for x in dense) == len(vector)
                f.write(struct.pack(f"<{width}i", *dense))
        exe = temp / "verify"
        subprocess.run(["c++", "-O3", "-std=c++17", str(CPP), "-o", str(exe)], check=True)
        exact = json.loads(subprocess.check_output([str(exe), str(MATRIX), str(binary)], text=True))
    assert exact["exact_zero_residual_checks"] == 65 * rows
    free = source["free_columns"]
    assert len(free) == 65
    free_diagonal = []
    for k, vector in enumerate(source["basis"]):
        entries = {(tuple(r), tuple(a)): c for r, a, c in vector}
        coordinate = [entries.get(columns[p], 0) for p in free]
        assert all(value == 0 for l, value in enumerate(coordinate) if l != k), (k, coordinate)
        assert coordinate[k] != 0
        free_diagonal.append(coordinate[k])
    owners = defaultdict(list)
    for k, vector in enumerate(source["basis"]):
        for radical, active, coefficient in vector:
            owners[tuple(radical), tuple(active)].append((k, coefficient))
    physical_phase = json.loads(PHASE.read_text())["abstract_spinor_phase_from_physical"]
    gamma, c, _ = scalar.frame()
    spinor = image.spinor_maps(gamma, c, physical_phase, charge.charge_dual())
    product = 1
    physical_masks = set()
    for item in pivots["exterior_pivot_rows"]:
        k = item["copy"]
        candidates = [(abs(v[0][1]), pair, v[0][1]) for pair, v in owners.items()
                      if len(v) == 1 and v[0][0] == k]
        _, pair, coefficient = min(candidates)
        assert pair == (tuple(item["radical"]), tuple(item["active"]))
        assert coefficient == item["abstract_coefficient"]
        entries = [spinor[0][i] for i in pair[0]] + [spinor[1][i] for i in pair[1]]
        labels = [i for i, _ in entries]
        mask = sum(1 << i for i in labels)
        phase = complex(parity(labels))
        for _, pair_phase in entries:
            phase *= complex(*pair_phase)
        assert mask == item["physical_mask"] and [int(phase.real), int(phase.imag)] == item["physical_phase"]
        physical_masks.add(mask)
        product *= coefficient
    assert len(physical_masks) == 65
    assert product == pivots["exterior_pivot_minor_diagonal_product"]
    assert pivots["W320_highest_copies"] == 2 and pivots["paired_invariant_target_dimension"] == 130
    report = {"schema": "theta11-j5-128-exact-basis-independent-audit-v1", "passed": True,
              "exact_raising": exact, "free_column_diagonal": free_diagonal, "physical_pivots": 65,
              "exterior_diagonal_product": product, "paired_target_dimension": 130,
              "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, MATRIX, PIVOTS, PHASE, CPP)},
              "scope": "All 65 exact j5/type128 highest vectors replayed on all 236696 raising rows with integer arithmetic, independent free-column diagonal and mutation. Unique exterior pivots and corrected R·J physical masks/phases checked, yielding 2 times 65 coordinate injection. Abstract target and physical pairing only; no lift or selector claim."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
