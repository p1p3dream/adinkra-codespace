#!/usr/bin/env python3
"""Exact first low-type and horizontal screen for a strict four-form parent."""
import hashlib
import itertools
import json
import struct
import sys
from collections import Counter
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(Path(__file__).resolve().parent))
import p06_grade18_h3_type768_character as spin9
import vector_grade14_strict_source_character_bound as oldchar
import vector_grade14_transverse_scalar_coordinate_charge_dual as frame
from form165_parent_horizontal_gate import rank_mod

OUT = ROOT / "results/direct_splitting_fourform330_first_20261031/receipt.json"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def physical_characters():
    v, s = spin9.VECTOR, spin9.SPINOR
    p44 = Counter(spin9.add(v[i], v[j])
                  for i, j in itertools.combinations_with_replacement(range(9), 2))
    p44[(0, 0, 0, 0)] -= 1
    p84 = spin9.exterior(v, 3)
    p128 = spin9.tensor(Counter(v), Counter(s))
    p128.subtract(Counter(s))
    return {"44": p44, "84": p84, "128": p128}


def main():
    assert sha(frame.GAMMA) == frame.GAMMA_SHA
    physical = physical_characters()
    radical2 = spin9.exterior(spin9.SPINOR, 2)
    radical1 = Counter(spin9.SPINOR)
    k36_n2 = {name: spin9.multiplicity(spin9.tensor(char, radical2), (2, 2, 0, 0))
              for name, char in physical.items()}
    k16_n1 = {name: spin9.multiplicity(spin9.tensor(char, radical1), (1, 1, 1, 1))
              for name, char in physical.items()}
    assert k36_n2 == {"44": 1, "84": 1, "128": 0}
    assert k16_n1 == {"44": 0, "84": 1, "128": 0}
    assert oldchar.multiplicity((3, 1, 1, 1), oldchar.weights_exterior(2), (3, 3, 3, 3)) == 0

    g = np.array(struct.unpack_from("<11264h", frame.GAMMA.read_bytes(), 72),
                 dtype=np.int64).reshape(11, 32, 32)
    charge = np.zeros((32, 32), dtype=np.int64)
    for a in range(32):
        charge[a, 31 - a] = -1 if (a & 21).bit_count() & 1 else 1
    assert np.array_equal(charge.T, -charge)
    eye = np.eye(32, dtype=np.int64)
    p, n = g[1], g[6]
    assert np.array_equal(p @ p, np.zeros((32, 32), dtype=np.int64))
    assert np.array_equal(n @ n, np.zeros((32, 32), dtype=np.int64))
    assert np.array_equal(p @ n + n @ p, eye)
    screen = [g[0]]
    for a in range(2, 6):
        screen.extend((g[a] + g[a + 5], g[a] - g[a + 5]))
    assert [int((h @ h)[0, 0]) for h in screen] == [1, 1, -1, 1, -1, 1, -1, 1, -1]
    rows = []
    block_counts = []
    mutation_detected = False
    for i, j in itertools.combinations(range(9), 2):
        # 2 Gamma_[p n] = 2 Gamma_p Gamma_n - I, since {p,n}=I.
        bilinear = charge @ (2 * p @ n - eye) @ screen[i] @ screen[j]
        assert np.array_equal(bilinear.T, -bilinear)
        if not mutation_detected:
            wrong = charge @ (2 * p @ n) @ screen[i] @ screen[j]
            mutation_detected = not np.array_equal(wrong.T, -wrong)
        counts = [int(np.count_nonzero(block)) for block in (
            bilinear[:16, :16], bilinear[:16, 16:],
            bilinear[16:, :16], bilinear[16:, 16:])]
        assert counts == [0, 16, 16, 0]
        block_counts.append(counts)
        rows.append([int(x) for x in bilinear[:16, 16:].flatten()])
    assert mutation_detected
    ranks = {str(prime): rank_mod(rows, prime)[0] for prime in (65521, 65537)}
    assert ranks == {"65521": 36, "65537": 36}
    report = {
        "schema": "direct-splitting-fourform330-first-gate-v1",
        "passed": True,
        "parent": "Lambda4(V) tensor C_sigma, L330(C,u)=(C Gamma4)_[ij] W(D_i wedge D_j) C^abcd u",
        "parent_spin9_branching": {"126": 1, "84": 2, "36": 1},
        "guaranteed_constrained_source_multiplicities": {
            "K36_N2_by_left_physical": k36_n2,
            "K16_N1_by_left_physical": k16_n1,
        },
        "source_36_constraint_reason": "M_sigma image has no 36; N_old image is 672 tensor (44+84|128), and 672 has multiplicity zero in 128 tensor 36. Therefore both constraints vanish on the complete K36 lattice.",
        "polarization": "p wedge n wedge Lambda2(screen9), with p=v1,n=w1",
        "gamma_convention": "2 C Gamma_[p n] Gamma_i Gamma_j = C (2 Gamma_p Gamma_n-I) Gamma_i Gamma_j",
        "bilinear_blocks_per_polarization": block_counts[0],
        "all_36_bilinear_blocks_match": True,
        "horizontal_one_radical_rank": ranks,
        "omitted_contraction_mutation_detected": mutation_detected,
        "bindings": {str(path.relative_to(ROOT)): sha(path) for path in (
            frame.GAMMA,
            ROOT / "docs/constrained-construction-physical-socle-actual-two-constraint-bridge-20260913.md",
        )},
        "boundary": "Exact character/source-membership and null horizontal operator screen only. A nonzero scalar Fhat overlap and the full odd16 transfer have not been computed. The 84/126 polarizations and all higher-grade maps are not classified. No physical-head or irreducibility claim.",
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"receipt": str(OUT.relative_to(ROOT)), "sha256": sha(OUT), "rank": ranks}))


if __name__ == "__main__":
    main()
