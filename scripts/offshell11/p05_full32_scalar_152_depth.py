"""Radical-degree separation for the mixed scalar envelope on the fixed null trait."""
import json
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from flint import nmod_mat

from p05_full32_scalar_physical_filtration import word

DATA = Path(__file__).resolve().parents[2] / "docs/11d-offshell-work/P05"
PINS = {
    "one120_selector": "6e69a90962659a9dc6d51213fe55cae1bb86ebb1ea9f42da6460a420f1c67c88",
    "ordinary_ward": "76ed3d50bfc5e4e6c5fd03f138412a8a604bc11e78563d15af4d09fd9c8a0efc",
}


def run():
    inputs = {}
    for key, digest in PINS.items():
        raw = (DATA / f"p05_full32_scalar_{key}-20261203.json").read_bytes()
        assert sha256(raw).hexdigest() == digest
        inputs[key] = json.loads(raw)
    selector = inputs["one120_selector"]
    assert selector["spinor_pair_contribution_to_same_entry"] == 0
    assert selector["rest_top_radical_to_empty_entry_positive_selection"] == "3/4096"
    orders = inputs["ordinary_ward"]["paired_diagonal_orders_in_degree_2_then_3"]
    assert orders == [24, 20]
    axes = range(16)
    labels = [a for k in (1, 2) for a in combinations(axes, k)]
    cols = [(a, sum(1 << j for j in a)) for a in labels]
    prime = 101
    out = []
    for parity in (0, 1):
        panel = []
        for r in range(parity, 5, 2):
            for I in combinations(axes, r):
                mask = sum(1 << j for j in I)
                row = []
                for A, col in cols:
                    k = len(A)
                    hadamard = (-1) ** ((col & mask).bit_count())
                    sign = (-1) ** (k*r + k*(k-1)//2)
                    assert word(A + I + A) == (sign * hadamard, mask)
                    row.append(hadamard)
                panel.append(row)
            rank = nmod_mat(panel, prime).rank()
            assert rank == min(len(panel), len(labels))
            out.append([r, len(panel), rank])
    assert out == [[0,1,1],[2,121,121],[4,1941,136],[1,16,16],[3,576,136]]
    max_depth = max(next(r for r, _, rank in out if r % 2 == p and rank == len(cols))
                    for p in (0, 1))
    assert 32 - 2 * max_depth == orders[0]
    return dict(input_sha256=PINS, prime=prime, columns=len(cols),
                parity_cumulative_panels_r_rows_exact_rank=out,
                max_radical_degree_upper_bound=max_depth,
                ordinary_pairing_power_of_s=orders[0],
                minimum_degree_zero_row_power_before_scalar=32-2*max_depth,
                degree_zero_spectator_dimensions=[44,84,128],
                nonordinary_nullity_lower_bound_per_parity=128*44,
                scope="Fixed W152 scalar saturated trait, regular invariant kinetic with physical ordinary kernel. Extra kernel is not a propagating pole count; gauge conclusion requires generic nondegeneracy.")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
