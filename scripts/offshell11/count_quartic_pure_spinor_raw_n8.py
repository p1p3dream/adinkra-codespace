#!/usr/bin/env python3
"""Exact character counts for the raw N=8 to minimal pure-spinor degree-3 gate."""
from collections import Counter
from itertools import combinations_with_replacement, permutations, product
from math import comb
import json

BASE = 64


def pack(w):
    # All coordinates queried in products and Weyl sums lie in (-32, 32).
    return sum(x * BASE**i for i, x in enumerate(w))


def spin(rank):
    return list(map(pack, product((-1, 1), repeat=rank)))


def vector(rank):
    return [0] + [2 * sign * BASE**i for i in range(rank) for sign in (-1, 1)]


def exterior(weights, n):
    result = [Counter({0: 1})] + [Counter() for _ in range(n)]
    for w in weights:
        for i in range(n, 0, -1):
            for old, c in result[i - 1].items():
                result[i][old + w] += c
    assert [sum(c.values()) for c in result] == [comb(len(weights), i) for i in range(n + 1)]
    return result


def symmetric(weights, n):
    return Counter(sum(c) for c in combinations_with_replacement(weights, n))


def conv(first, second):
    result = Counter()
    for a, an in first.items():
        for b, bn in second.items():
            result[a+b] += an * bn
    return result


def signed_rho(rank):
    rho = tuple(range(2*rank-1, 0, -2))
    terms = []
    for perm in permutations(range(rank)):
        sign = (-1)**sum(perm[i] > perm[j] for i in range(rank) for j in range(i+1, rank))
        for flips in product((-1, 1), repeat=rank):
            terms.append((pack(rho)-pack(flips[i]*rho[perm[i]] for i in range(rank)),
                          sign * (-1)**flips.count(-1)))
    return terms


def coefficient(left, right, w=0):
    return sum(c * right.get(w-a, 0) for a, c in left.items())


def mult(terms, left, right=None, highest=0):
    if right is None:
        return sum(sign * left.get(highest+shift, 0) for shift, sign in terms)
    return sum(sign * coefficient(left, right, highest+shift) for shift, sign in terms)


def split_pure_spinor():
    s = spin(5)
    v = vector(5)
    sc, vc = Counter(s), Counter(v)
    s2, s3, s4 = [symmetric(s, j) for j in range(2, 5)]
    i3 = conv(vc, sc)
    # First ghost syzygy: 11+55 in degree 4; no degree 3 syzygy.
    syz4 = vc + exterior(v, 2)[2]
    p = [Counter({0: 1}), sc, s2-vc, s3-i3, s4-conv(vc, s2)+syz4]
    assert [sum(c.values()) for c in p] == [1, 32, 517, 5632, 46618]
    # Verify subtractions never needed clipping, including the degree-four
    # virtual-character intermediate where the syzygy must be added first.
    exact_p4 = s4.copy()
    exact_p4.subtract(conv(vc, s2))
    exact_p4.update(syz4)
    assert min(exact_p4.values()) >= 0 and +exact_p4 == p[4]
    split = []
    for g, ch in enumerate(p):
        rows = [Counter() for _ in range(g+1)]
        for w, n in ch.items():
            boost = (w+32) % BASE - 32
            assert -g<=boost<=g and (g-boost)%2==0
            rows[(g-boost)//2][(w-boost)//BASE] = n
        assert sum(sum(c.values()) for c in rows) == sum(ch.values())
        split.append(rows)
    return p, split, s3, i3


def main():
    p, split, s3, i3 = split_pure_spinor()
    b5, b4 = signed_rho(5), signed_rho(4)
    ex5, ex4 = exterior(spin(5), 13), exterior(spin(4), 16)
    v9, s16 = vector(4), Counter(spin(4))
    even = (symmetric(v9, 2) - Counter({0: 1})) + exterior(v9, 3)[3]
    odd = conv(Counter(v9), s16) - s16
    assert [sum(c.values()) for c in (even, odd)] == [128, 128]
    physical = (even, odd)
    src_pieces = [symmetric(v9, 2) - Counter({0: 1}), exterior(v9, 3)[3]]
    assert [mult(b4, c, ex4[8]) for c in src_pieces] == [1, 1]
    assert mult(b4, odd, ex4[8]) == 0
    # Independent archived dimension controls, not inputs to the X counts.
    control = [[mult(b5, c, ex5[4], pack(w)) for c in (s3, i3, p[3])]
               for w in ((1, 1, 1, 1, 1), (3, 1, 1, 1, 1))]
    assert control == [[14, 6, 8], [31, 13, 18]]
    rows = []
    for m in range(5):
        r = 13-2*m
        dims = [mult(b5, c, ex5[r], 2*m) for c in (s3, i3, p[3])]
        assert dims[0]-dims[1] == dims[2]
        singlets, next_vectors, zero_weight, by_b = 0, 0, 0, []
        for b in range(4):
            a, l = 8-2*m-b, b+5
            if a >= 0:
                exterior_pair = conv(ex4[a], ex4[l])
                k = mult(b4, split[3][b], exterior_pair)
                zero_weight += coefficient(split[3][b], exterior_pair)
                singlets += k
                by_b.append(k)
            else:
                by_b.append(0)
            if a >= 1:
                next_vectors += mult(b4, split[3][b], conv(ex4[a-1], ex4[l+1]), 2)
        assert zero_weight == coefficient(p[3], ex5[r], 2*m)
        assert 0 <= dims[2] <= singlets and singlets-dims[2]<=next_vectors
        rows.append(dict(m=m, r=r, ambient=dims[0], ideal=dims[1], X=dims[2],
                         chart_transverse_singlets=singlets,
                         chart_transverse_singlets_by_b=by_b,
                         raw_chart_zero_transverse_weight_dim=zero_weight,
                         null_rotation_vector_panel=next_vectors))
    panels = []
    for g in range(5):
        by_b, raw_by_b, zero_by_b = [], [], []
        for b in range(min(g, 3)+1):
            n = 13+b
            sd = physical[(g-n) % 2]
            ch = conv(sd, ex4[n])
            by_b.append(mult(b4, split[g][b], ch))
            zero_by_b.append(coefficient(split[g][b], ch))
            raw_by_b.append(sum(split[g][b].values()) * sum(ch.values()))
        panels.append(dict(g=g, character=g-6, invariant_dim=sum(by_b),
                           invariant_dim_by_b=by_b,
                           raw_morita_parity_dim=sum(raw_by_b),
                           raw_morita_zero_transverse_weight_dim=sum(zero_by_b),
                           raw_morita_parity_dim_by_b=raw_by_b))
    rank = 0
    for panel in panels[:4]:
        # Ordinary pure-spinor reference cohomology in this band:
        # gauge stage exact in g=0,1,2, one physical Morita scalar in g=3.
        rank = panel["invariant_dim"] - rank - (panel["g"] == 3)
        panel["outgoing_rank_from_reference_cohomology"] = rank
        assert rank >= 0
    print(json.dumps(dict(
        pure_spinor_degree_dims=[sum(ch.values()) for ch in p],
        evaluation=rows, panels=panels, source_even_singlets_by_type=[1, 1],
        archived_B5_controls_32_320_ambient_ideal_quotient=control,
        control="Signed B5 and B4 Weyl multiplicities; B5 versus split B4 raw weight coefficient cross-check; degree-three ideal removed before formation of X; dimensions only."), indent=2))


if __name__ == "__main__":
    main()
