#!/usr/bin/env python3
"""Exact primitive C[p²] generator inventory for four-form Lorentz source maps."""
from __future__ import annotations

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

from p06_psi_q2_hom_inventory import SOURCE, VECTOR, add, decompose, sym_weights, tensor
from p06_curvature_fourform_grade26_hom_independent import fixture

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/11d-offshell-work/P06/actual-image-curvature-fourform-source-hom-exact-inventory.json"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def lambda_one_twice(label: str) -> int:
    return 2 * sum(map(int, label[:4])) + int(label[4])


def main() -> None:
    targets = {n: fixture(max(n, 32 - n)) for n in range(33)}
    maxima = {n: max(lambda_one_twice(label) for label in target)
              for n, target in targets.items()}
    assert maxima == {n: min(n, 32 - n) for n in range(33)}
    assert targets[16]["80000"] == 1
    form = Counter(add(*(VECTOR[i] for i in positions))
                   for positions in itertools.combinations(range(11), 4))
    assert sum(form.values()) == 330 and decompose(form) == {"00010": 1}
    rows = []
    for m in range(10):
        harmonic = sym_weights(m) - sym_weights(m - 2) if m >= 2 else sym_weights(m)
        source = decompose(tensor(harmonic, form))
        per_level = {n: sum(source[label] * targets[n][label] for label in source)
                     for n in range(33)}
        rows.append({"harmonic_momentum_degree": m,
                     "source_irreps": source,
                     "generator_count": sum(per_level.values()),
                     "target_level_counts": {str(n): count for n, count in per_level.items() if count}})
    counts = [row["generator_count"] for row in rows]
    assert counts == [18, 22, 70, 58, 72, 38, 22, 7, 3, 0]
    assert sum(counts) == 310
    assert min(lambda_one_twice(label) for label in rows[9]["source_irreps"]) == 16
    receipt = {
        "schema": "p06-fourform-source-hom-exact-C[s]-inventory-v1",
        "passed": True,
        "ring": "C[s] with s=p², deg_p(s)=2; source grade n−2q shifts by −4 under s",
        "fischer_decomposition": "Sym^q(V)=direct_sum_{k=0..floor(q/2)} s^k H^(q−2k)(V)",
        "target_max_twice_first_orthogonal_coordinate": {str(n): value for n, value in maxima.items()},
        "global_target_lambda1_max": 8,
        "analytic_bound": "A highest constituent of H^m(V) tensor Lambda4(V) has first orthogonal coordinate at least m−1. For m>=10 this exceeds every scalar-superfield target, whose first coordinate is at most 8.",
        "exact_m9_stop": "The four exact H^9(V) tensor Lambda4(V) irreps have zero Hom overlap with every target level, so primitive momentum degree is at most 8.",
        "rows": rows,
        "free_C_s_rank": sum(counts),
        "max_primitive_momentum_degree": 8,
        "presentation": "E=direct_sum_{n=0..32,m=0..8} C[s] tensor Hom_Spin11(H^m(V) tensor Lambda4(V), Lambda^n(S)). Each matching channel is a free generator at bidegree (n,m); all polynomial source Hom maps are C[s]-linear combinations of these 310 generators.",
        "remaining_relations": "This is only the source-Hom free module. The finite matrices for restriction to regular ker i_p, M_sigma, N_old, Fhat, and the intrinsic selector still need exact CG entries and integral lattice normalization before a complete stopping theorem follows.",
        "scope": "Complete primitive source-Hom generation for this single four-form parent and scalar-superfield target, not a universal construction or selector theorem.",
        "input_sha256": {str(SOURCE.relative_to(ROOT)): sha(SOURCE)},
    }
    OUT.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(sha(OUT))


if __name__ == "__main__":
    main()
