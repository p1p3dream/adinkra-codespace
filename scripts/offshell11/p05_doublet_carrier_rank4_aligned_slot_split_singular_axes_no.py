"""Exclude all four axis charts in the singular non-reversal slot-split case."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from p05_doublet_carrier_rank4_aligned_slot_split_singular_finite import (
    I0, P, U0, build_probe_forms, det, interpolate,
)
from p05_doublet_carrier_spin4_returns import read
from p05_doublet_gauge_spin32 import s


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    _, ph = read("p05_doublet_carrier_rank4_aligned_slot_split_singular_finite-20261202.json",
                 "e1fe735c3ff0399bfb7777857a43f42a40adfe4daf0d7b04d62c6d90b99b17a7")
    tn, lift, (_, _, _, _, _, _, reverse_rank, kernel_delta) = build_probe_forms()
    assert reverse_rank == 2 and kernel_delta != 0
    cases = []
    for slot in (0, 1):
        for axis in ((1, 0), (0, 1)):
            def coords(a, b):
                return (*axis, a, b) if slot == 0 else (a, b, *axis)

            q = interpolate([tn(*coords(1, j)) for j in range(3)])
            d = interpolate([lift(*coords(1, j)) for j in range(7)])
            assert q[-1] == tn(*coords(0, 1)) != 0
            assert d[-1] == lift(*coords(0, 1))
            # Keep formal degrees (2,6), even when D has a root at infinity.
            M = np.zeros((8, 8), dtype=np.int64)
            for j in range(6):
                M[j, j:j + 3] = q
            for j in range(2):
                M[6 + j, j:j + 7] = d
            det_m = det(M)
            assert det_m != 0
            cases.append(dict(fixed_slot=slot, axis=list(axis),
                              TN_coefficients=list(map(int, q)), lift_coefficients=list(map(int, d)),
                              infinity_values=[int(q[-1]), int(d[-1])],
                              homogeneous_resultant=det_m))
    # Removing ac-bd from the characteristic-zero lift form lowers its
    # homogeneous bidegree by (1,1). Check the quotient against the TN form
    # at the first-slot specialization [1:1], where ac-bd = 1-t.
    t = s.symbols("t")
    q = interpolate([tn(1, 1, 1, j) for j in range(3)])
    d = interpolate([lift(1, 1, 1, j) for j in range(7)])
    S = s.Poly.from_list(list(map(int, d[::-1])), t, modulus=P)
    D1 = S.exquo(s.Poly(1 - t, t, modulus=P))
    assert D1.degree() == 5 and int(D1.LC()) % P == -int(d[-1]) % P
    D1c = [int(D1.nth(j)) % P for j in range(6)]
    syl = np.zeros((7, 7), dtype=np.int64)
    for j in range(5):
        syl[j, j:j+3] = q
    for j in range(2):
        syl[5+j, j:j+6] = D1c
    result = det(syl)
    assert result != 0 and q[-1] != 0

    receipt = dict(schema="p05-full-visible-four-aligned-singular-non-reversal-tight-atlas-v1",
                   finite_atlas_sha256=ph, split_prime=P, i_image=I0, graph_image=U0,
                   cases=cases, reciprocal_probe_rank_mod_prime=reverse_rank,
                   invalid_kernel_slot_delta_mod_prime=kernel_delta,
                   divided_lift_coefficients_at_11=D1c, divided_lift_bidegree=[5, 5],
                   divided_homogeneous_resultant_mod_prime=result, resultant_degree=20,
                   distinct_invalid_kernel_pairs=2, minimum_each_invalid_order=4,
                   maximum_admissible_complex_projected_pairs_per_graph_root=12,
                   scope="all four axis slot supports excluded; finite bound tightened in the singular aligned non-reversal chart only")
    data = (json.dumps(receipt, indent=2) + "\n").encode()
    args.out.write_bytes(data)
    print(sha256(data).hexdigest())


if __name__ == "__main__":
    main()
