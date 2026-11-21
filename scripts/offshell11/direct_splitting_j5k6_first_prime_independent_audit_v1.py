#!/usr/bin/env python3
"""Independent B4 character, signed-edge and modular-residual audit for j5/k6."""

import hashlib
import itertools
import json
import math
import struct
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "results/direct_splitting_fourform330_d1_20261031"
CPP = ROOT / "scripts/offshell11/direct_splitting_j5k6_mod_residual_independent_v1.cpp"
OUT = BASE / "theta11_j5_theta12_k6_first_prime_independent_audit_v1.json"
CASES = (
    ("theta11_target_sparse_j5_16", 5, 11, (1, 1, 1, 1), 24),
    ("theta11_target_sparse_j5_128", 5, 11, (3, 1, 1, 1), 65),
    ("theta12_sparse_kernel_k6_36", 6, 12, (2, 2, 0, 0), 34),
    ("theta12_sparse_kernel_k6_84", 6, 12, (2, 2, 2, 0), 51),
    ("theta12_sparse_kernel_k6_126", 6, 12, (2, 2, 2, 2), 65),
)
RHO = (7, 5, 3, 1)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def spin_weight(i):
    return tuple(1 - 2 * ((i >> (3 - a)) & 1) for a in range(4))


def char(degree):
    return Counter(tuple(sum(spin_weight(i)[a] for i in indices) for a in range(4))
                   for indices in itertools.combinations(range(16), degree))


def multiplicity(first, second, highest):
    left, right = char(first), char(second)
    total = 0
    for permutation in itertools.permutations(range(4)):
        inversions = sum(permutation[i] > permutation[j]
                         for i in range(4) for j in range(i + 1, 4))
        for signs in itertools.product((-1, 1), repeat=4):
            moved = tuple(signs[a] * RHO[permutation[a]] for a in range(4))
            target = tuple(highest[a] + RHO[a] - moved[a] for a in range(4))
            count = sum(n * right[tuple(target[a] - weight[a] for a in range(4))]
                        for weight, n in left.items())
            total += (-1 if inversions & 1 else 1) * math.prod(signs) * count
    return total


def raised(i, root):
    bits = [(i >> q) & 1 for q in (3, 2, 1, 0)]
    if root < 3:
        if (bits[root], bits[root + 1]) != (1, 0):
            return None
        bits[root], bits[root + 1] = 0, 1
    else:
        if bits[3] != 1:
            return None
        bits[3] = 0
    return sum(bits[a] << (3 - a) for a in range(4))


def orientation(items):
    if len(set(items)) != len(items):
        return 0
    return -1 if sum(items[i] > items[j]
                     for i in range(len(items)) for j in range(i + 1, len(items))) & 1 else 1


def prefix_edges(matrix, radical_degree, total_degree, highest):
    active_by_weight = defaultdict(list)
    for active in itertools.combinations(range(16), total_degree - radical_degree):
        weight = tuple(sum(spin_weight(i)[a] for i in active) for a in range(4))
        active_by_weight[weight].append(active)
    columns = []
    for radical in itertools.combinations(range(16), radical_degree):
        weight = tuple(sum(spin_weight(i)[a] for i in radical) for a in range(4))
        need = tuple(highest[a] - weight[a] for a in range(4))
        for active in active_by_weight.get(need, ()):
            columns.append((radical, active))
            if len(columns) == 3:
                break
        if len(columns) == 3:
            break
    assert len(columns) == 3
    rows = {}
    for column, (radical, active) in enumerate(columns):
        for root in range(4):
            for factor, items in enumerate((radical, active)):
                for slot, old in enumerate(items):
                    nxt = raised(old, root)
                    if nxt is None:
                        continue
                    changed = items[:slot] + (nxt,) + items[slot + 1:]
                    sign = orientation(changed)
                    if not sign:
                        continue
                    key = (root, tuple(sorted(changed)), active) if factor == 0 else (root, radical, tuple(sorted(changed)))
                    row = rows.setdefault(key, {})
                    row[column] = row.get(column, 0) + sign
    with matrix.open("rb") as handle:
        assert handle.read(8) == b"B4KERN01"
        version, width, nrows, nnz = struct.unpack("<IIIQ", handle.read(20))
        assert version == 1 and width > 0 and nrows > 0 and nnz > 0
        for row_index, expected in enumerate(rows.values()):
            count = struct.unpack("<I", handle.read(4))[0]
            observed = dict(struct.unpack("<Ii", handle.read(8)) for _ in range(count))
            assert all(observed.get(column) == value for column, value in expected.items()), row_index
    return {"first_three_weight_columns": [[list(a), list(b)] for a, b in columns],
            "signed_prefix_rows_checked": len(rows),
            "signed_prefix_edges_checked": sum(len(row) for row in rows.values())}


def main():
    assert not OUT.exists()
    with tempfile.TemporaryDirectory(prefix="j5k6-mod-audit-") as temp:
        executable = Path(temp) / "verify"
        subprocess.run(["c++", "-O3", "-std=c++17", str(CPP), "-o", str(executable)], check=True)
        entries = []
        for stem, radical_degree, total_degree, highest, expected in CASES:
            receipt = BASE / f"{stem}.json"
            matrix = BASE / f"{stem}.bin"
            modular = BASE / f"{stem}_p65521.bin"
            published = json.loads(receipt.read_text())
            assert published["passed"] and published["binary_sha256"] == sha(matrix)
            character = multiplicity(radical_degree, total_degree - radical_degree, highest)
            assert character == expected == published["character_nullity"]
            result = json.loads(subprocess.check_output([str(executable), str(matrix), str(modular)], text=True))
            assert result["kernel_vectors"] == expected
            assert result["width"] == published["weight_columns"]
            assert result["rows"] == published["raising_rows"]
            assert result["entries"] == published["nonzero_entries"]
            prefix = prefix_edges(matrix, radical_degree, total_degree, highest)
            entries.append({"stem": stem, "independent_character_multiplicity": character,
                            "matrix_receipt_sha256": sha(receipt), "matrix_sha256": sha(matrix),
                            "modular_kernel_sha256": sha(modular), **result, **prefix})
    report = {"schema": "direct-splitting-j5-k6-first-prime-independent-audit-v1",
              "passed": True, "entries": entries,
              "verifier_source_sha256": sha(CPP),
              "scope": "Independent B4 Weyl alternant multiplicities, five sparse binary headers and hashes, first-three-column signed raising edges, every modular kernel-vector residual on every matrix row, free-column independence, and one-entry mutation. Rank numbers are read from the first-prime kernel binaries rather than independently re-eliminated. Exact highest basis still requires characteristic-zero reconstruction and exact raising residual checks."}
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(OUT.relative_to(ROOT), sha(OUT))


if __name__ == "__main__":
    main()
