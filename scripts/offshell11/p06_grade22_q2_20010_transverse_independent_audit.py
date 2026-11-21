#!/usr/bin/env python3
"""Independent nonzero transverse 20010 projection in Sym2(V) tensor Lambda4(V)."""

import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np

from p06_psi_q2_hom_inventory import VECTOR, add, decompose, sym_weights, tensor

ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "docs/11d-offshell-work/P06"
OUT = BASE / "actual-image-curvature-fourform-grade22-q2-20010-transverse-independent-audit.json"
LABELS = (1, 2, 3, 4, 5, 0, -5, -4, -3, -2, -1)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def simple_raising(root):
    matrix = np.zeros((11, 11), dtype=np.int64)
    if root < 4:
        k = root + 1
        matrix[LABELS.index(k), LABELS.index(k + 1)] = 1
        matrix[LABELS.index(-(k + 1)), LABELS.index(-k)] = -1
    else:
        matrix[LABELS.index(5), LABELS.index(0)] = 2
        matrix[LABELS.index(0), LABELS.index(-5)] = -1
    return matrix

def first_orthogonal_weight(dynkin):
    a = [int(x) for x in dynkin]
    return a[0] + a[1] + a[2] + a[3] + a[4] / 2

def main():
    roots = [simple_raising(i) for i in range(5)]
    raise_e1 = roots[4]
    for i in (3, 2, 1, 0):
        raise_e1 = roots[i] @ raise_e1 - raise_e1 @ roots[i]
    nonzero = [(LABELS[i], LABELS[j], int(raise_e1[i, j]))
               for i in range(11) for j in range(11) if raise_e1[i, j]]
    assert nonzero == [(1, 0, 2), (0, -1, -1)]
    z = LABELS.index(0)
    v1 = LABELS.index(1)
    A = tuple(LABELS.index(i) for i in (1, 2, 3, 4))
    assert all(raise_e1[:, j].sum() == 0 for j in A)
    # E_e1 acts only on the two symmetric z slots. In monomial notation:
    # E(z^2 A)=4 z v1 A, E^2(z^2 A)=8 v1^2 A.
    first = 2 * int(raise_e1[v1, z])
    second = first * int(raise_e1[v1, z])
    assert (first, second) == (4, 8)
    fourform = Counter(add(*(VECTOR[i] for i in wedge))
                       for wedge in itertools.combinations(range(11), 4))
    irreps = decompose(tensor(sym_weights(2), fourform))
    assert irreps == {"00010": 2, "10002": 1, "10100": 1, "20010": 1}
    first_weights = {name: first_orthogonal_weight(name) for name in irreps}
    assert first_weights == {"00010": 1, "10002": 2, "10100": 2, "20010": 3}
    # E_e1^2 raises the first orthogonal weight from 1 to 3. The unique
    # domain summand able to contain the result is 20010. Its highest line
    # is exactly v1^2 tensor (v1 wedge v2 wedge v3 wedge v4).
    assert second != 0 and irreps["20010"] == 1
    result = {
        "schema": "p06-grade22-q2-20010-transverse-independent-audit-v1",
        "passed": True,
        "source": "p=z, A=v1 wedge v2 wedge v3 wedge v4; tensor z^2 tensor A",
        "root_operator": "E_e1=[E1,[E2,[E3,[E4,E5]]]]",
        "root_vector_nonzero_entries": nonzero,
        "first_raise_coefficient": first,
        "second_raise_highest_coefficient": second,
        "domain_decomposition": irreps,
        "first_orthogonal_highest_weights": first_weights,
        "conclusion": "The transverse physical q2 source has a nonzero 20010 projection, because E_e1^2 is nonzero and only the unique 20010 domain summand reaches first weight 3.",
        "scope": "Exact source-side projection at nonnull p=z. It is not a target theta26 embedding, C_sigma membership, selector test, or full grade22 relation classification.",
    }
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(OUT, sha(OUT))

if __name__ == "__main__":
    main()
