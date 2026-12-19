"""Exact deep panels in the scalar envelope with right degrees <=3 and complements."""
from itertools import combinations
from math import comb
import json
from flint import nmod_mat


def kr(n, r, k):
    """Sum of intersection signs on the k-subsets at a fixed r-subset."""
    return sum((-1)**j * comb(r, j) * comb(n-r, k-j)
               for j in range(min(k, r)+1) if k-j <= n-r)


def response(rs, v, n=16):
    return [sum(c * kr(n, r, k) for k, c in enumerate(v)) for r in rs]


def run():
    q = 101
    cols = [sum(1 << j for j in a) for k in range(4)
            for a in combinations(range(16), k)]
    dist = [[(a ^ b).bit_count() for a in cols] for b in cols]
    def bound(rs, count):
        # Rectangular panel P is not materialized. rank(P^T P mod q) <= rank_Q(P).
        g = [sum(kr(16, d, r) for r in rs) % q for d in range(17)]
        return nmod_mat([[g[d] for d in row[:count]] for row in dist[:count]], q).rank()
    sizes = [len(cols[:137]),len(cols)]
    assert len(cols) == 697
    even, odd, std = [-352,77,-12,1], [-220,55,-10,1], [55,-10,1]
    assert response([0,2,4,6], even) == [0,0,0,-64]
    assert response([1,3,5,7], odd) == [0,0,0,-64]
    assert response([1,3,5], std, 14) == [0,0,16]
    small = [bound(rs,137) for rs in ([0,2,4], [1,3,5])]
    big = [bound(rs,697) for rs in ([0,2,4], [0,2,4,6], [1,3,5], [1,3,5,7])]
    assert small == [137,137] and big == [681,697,696,697], (small,big)
    return dict(prime=q, columns_through_degree_two_and_three=sizes,
                small_ranks_even_through_four_odd_through_five=small,
                cubic_ranks_even_4_even_6_odd_5_odd_7=big,
                even_symmetric_coefficients=even, odd_symmetric_coefficients=odd,
                even_sum_zero_coefficients_on_layers_1_2_3=std,
                scope="Whole paired exterior-degree envelope on the scalar normal trait; no selected +120 projection, Ward coupling, gauge or physical kernel assertion.")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
