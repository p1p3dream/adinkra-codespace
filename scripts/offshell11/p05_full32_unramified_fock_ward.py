"""Test a unimodular reference opposite Ward form on the unramified split Clifford trait."""
from hashlib import sha256
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
P05 = ROOT / "docs/11d-offshell-work/P05"


def run():
    inputs = {}
    for key in ("normal_pair", "opposite_ward"):
        path = P05 / f"p05_full32_scalar_{key}-20261203.json"
        data = json.loads(path.read_bytes())
        inputs[key] = sha256(path.read_bytes()).hexdigest()
        if key == "normal_pair":
            assert data["adapted_basis_orientation_in_archive"] == 1
    # Basis x_I, pairing to the unique complement. Store exact exponents of i.
    n = 16
    N = 1 << n
    I = np.arange(N, dtype=np.int64)
    wt = np.fromiter((k.bit_count() for k in range(N)), dtype=np.int64)
    S = sum(j * ((I >> j) & 1) for j in range(n))
    inversions = S - wt*(wt-1)//2
    z = [3]*8 + [1]*8  # inverse of iT acting on active and radical labels
    checks = []
    for shift in (0,1):
        phase = (sum((v+2*shift)*((I >> j) & 1) for j,v in enumerate(z))
                 + 2*inversions) % 4
        assert len(np.unique(I ^ (N-1))) == N
        for j,v in enumerate(z):
            xp = I ^ (1 << j)
            y = xp ^ (N-1)
            # For j absent these are two creation actions; if present both
            # contractions carry the same h=1 or delta. All other cells vanish.
            assert np.array_equal((I >> j) & 1, (y >> j) & 1)
            def flip_sign(m):
                return 2*wt[m & ((1 << j)-1)]
            lhs = flip_sign(y) + phase
            rhs = v + flip_sign(I) + 2*(wt[xp]+shift) + phase[xp]
            assert np.all((lhs-rhs) % 4 == 0)
        checks.append(n*N)
    D = 1 << 8
    return dict(reference_inputs=inputs, hyperbolic_weights=["1"]*8+["delta"]*8,
                reference_dimension=N, opposite_phases=["-i"]*8+["i"]*8,
                ward_nonzero_cells_checked_by_parity_shift=checks,
                reference_determinant_order_delta=0, active_simple_dimension=D,
                generic_Ward_ratio_determinant_power=N,
                matched_relative_index_modulus=2*D,
                target_if_256_simple_elementary_zeros=256,
                scope="Unramified complex trait, strict finite free charge module, integral opposite spin identification and generically invertible regular Ward kinetic. No theorem about arbitrary gauge complexes or comparison only of waves.")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
