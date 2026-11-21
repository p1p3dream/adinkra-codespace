#!/usr/bin/env python3
"""Independent exact integer highest-source audit for theta12 k6/type126."""

import hashlib
import itertools
import json
import struct
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
SOURCE = BASE / "theta12_source_highest_fast_k6_126.json"
MATRIX = BASE / "theta12_sparse_kernel_k6_126.bin"
CPP = ROOT / "scripts/offshell11/direct_splitting_exact_basis_residual_any_mutation_v2.cpp"
OUT = BASE / "theta12_k6_126_exact_basis_independent_audit_v1.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def weight(i):
    return tuple(1 - 2 * ((i >> (3-a)) & 1) for a in range(4))


def main():
    assert not OUT.exists()
    source = json.loads(SOURCE.read_text())
    assert source["passed"] and source["multiplicity"] == 65
    with MATRIX.open("rb") as f:
        assert f.read(8) == b"B4KERN01"
        version, width, rows, nonzero = struct.unpack("<IIIQ", f.read(20))
    assert (version, width, rows, nonzero) == (1, 144678, 348188, 1303288)
    by_weight = defaultdict(list)
    for active in itertools.combinations(range(16), 6):
        w = tuple(sum(weight(i)[a] for i in active) for a in range(4))
        by_weight[w].append(active)
    columns = []
    highest = (2, 2, 2, 2)
    for radical in itertools.combinations(range(16), 6):
        w = tuple(sum(weight(i)[a] for i in radical) for a in range(4))
        need = tuple(highest[a] - w[a] for a in range(4))
        columns.extend((radical, active) for active in by_weight.get(need, ()))
    assert len(columns) == width
    index = {pair: j for j, pair in enumerate(columns)}
    assert len(index) == width
    diagonal = []
    with tempfile.TemporaryDirectory(prefix="theta12-k6-126-exact-") as tmp:
        temp = Path(tmp)
        basis_file = temp / "basis.bin"
        with basis_file.open("wb") as f:
            f.write(b"B4EXACT1")
            f.write(struct.pack("<II", 65, width))
            for k, vector in enumerate(source["basis"]):
                dense = [0] * width
                for radical, active, coefficient in vector:
                    j = index[tuple(radical), tuple(active)]
                    assert dense[j] == 0
                    dense[j] = coefficient
                assert sum(bool(x) for x in dense) == len(vector)
                coordinates = [dense[p] for p in source["free_columns"]]
                assert len(coordinates) == 65 and coordinates[k]
                assert all(not x for l, x in enumerate(coordinates) if l != k)
                diagonal.append(coordinates[k])
                f.write(struct.pack(f"<{width}i", *dense))
        exe = temp / "verify"
        subprocess.run(["c++", "-O3", "-std=c++17", str(CPP), "-o", str(exe)], check=True)
        exact = json.loads(subprocess.check_output([str(exe), str(MATRIX), str(basis_file)], text=True))
    assert exact["exact_zero_residual_checks"] == 65 * rows
    report = {"schema": "theta12-k6-126-exact-basis-independent-audit-v1", "passed": True,
              "exact_raising": exact, "free_column_diagonal": diagonal,
              "bindings": {str(p.relative_to(ROOT)): sha(p) for p in (SOURCE, MATRIX, CPP)},
              "scope": "Independent B4 weight-column enumeration, all 65 exact highest source seeds checked against every 348188 sparse raising row, free-column diagonal independence and one-entry mutation. Characteristic-zero source basis only; no physical transport, correction image or lift claim."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
