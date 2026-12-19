"""Determinant-order veto for complete cubic-envelope lattices, not their subspaces."""
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
from flint import nmod_mat
from p05_full32_scalar_cubic_envelope import kr

root = Path(__file__).resolve().parents[2] / 'docs/11d-offshell-work/P05'


def run():
    raw = (root/'p05_full32_scalar_cubic_envelope-20261203.json').read_bytes()
    digest = sha256(raw).hexdigest()
    assert digest == '6513d4271bcf4e23335810a27921964d401b1491761275501c95d998a5d71663'
    certified = json.loads(raw)['cubic_ranks_even_4_even_6_odd_5_odd_7']
    labels = [sum(1 << j for j in A) for k in range(4)
              for A in combinations(range(16), k)]
    dist = [[(a ^ b).bit_count() for a in labels] for b in labels]
    ranks = []
    for t in range(8):
        rs = range(t % 2, t+1, 2)
        vals = [sum(kr(16,d,r) for r in rs) % 101 for d in range(17)]
        lb = nmod_mat([[vals[d] for d in row] for row in dist], 101).rank()
        if t <= 3:
            assert lb == sum(comb(16,r) for r in rs)
        else:
            assert lb == dict(zip([4,6,5,7],certified))[t]
        ranks.append(lb)
    layer = [x-(ranks[r-2] if r>=2 else 0) for r,x in enumerate(ranks)]
    assert layer == [1,16,120,560,560,120,16,1]
    simple = 1 << 16
    N = sum(layer)*simple
    W = sum(r*x for r,x in enumerate(layer))*simple
    shift = 32*N-4*W
    target = 4*256
    assert (N,W,shift) == (1394*simple,4879*simple,4*6273*simple)
    assert shift % simple == 0 and target % simple != 0
    return dict(envelope_sha256=digest, cumulative_by_degree=ranks,
                layer_counts_in_units_of_65536=layer, full_dimension=N,
                sum_of_radical_degrees=W, determinant_offset_in_s=shift,
                determinant_modulus_in_s=simple, simple_wave_target_in_s=target,
                selected_trait_necessary_reduced_weight_mod_64=(-1)%64,
                scope="Full cubic envelope, opposite saturated trait, regular generically invertible kinetic with exactly 256 simple delta zeros, all other factors units. Not a nullity veto or a verdict for a selected subcarrier.")


if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
