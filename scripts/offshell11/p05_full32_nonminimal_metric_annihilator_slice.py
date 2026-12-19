#!/usr/bin/env python3
"""Exterior-degree certificates for the structural metric annihilator subset."""
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path
import json

import p05_full32_cartan_offline_spin_overlap as O


def sign_insert(i, mask):
    return (-1)**((mask & ((1 << i)-1)).bit_count())


def theta(i, mask):
    return ((mask | (1 << i)), sign_insert(i, mask)) if not mask & (1 << i) else None


def act(word, mask):
    c = 1
    for i in reversed(word):
        if not mask & (1 << i):
            return None
        c *= sign_insert(i, mask)
        mask ^= 1 << i
    return mask, c


def on_theta(word, i, mask):
    p = theta(i, mask)
    if p is None:
        return None
    q = act(word, p[0])
    return None if q is None else (q[0], p[1]*q[1])


def main():
    p = (Path(__file__).resolve().parents[2]/'docs/11d-offshell-work/P05/'
         'p05_full32_nonminimal_bar_free_first_r-20261203.json')
    digest = sha256(p.read_bytes()).hexdigest()
    assert digest == '107e7c69880981e03f7ed040d8dd2536f30f606c9ca6fc60eb876c5d84a73fa4'
    # Check the monomial sign and sharpness of the structural threshold.
    # Relabeling exterior generators supplies every word of either length.
    a = tuple(range(6))
    b = tuple(range(7))
    checks = 0
    nonzero = 0
    for m in range(6):
        for ids in combinations(range(16),m):
            mask = sum(1 << i for i in ids)
            assert act(a,mask) is None and act(b,mask) is None
            for i in range(16):
                assert on_theta(b,i,mask) is None
                got = on_theta(a,i,mask)
                if i in a:
                    # This is the right graded commutator [a,theta_i].
                    ans = act(tuple(j for j in a if j != i),mask)
                    if ans is not None:
                        ans = ans[0], (-1)**(len(a)-1-a.index(i))*ans[1]
                else:
                    ans = None
                assert got == ans
                checks += 1
                nonzero += got is not None
    assert nonzero == 6
    assert on_theta(a,0,sum(1 << i for i in range(1,6))) == (0,-1)
    gamma=O.table(1)
    k=gamma[(1,)]
    ell=O.scale(gamma[(6,)],O.F(1,2))
    e=O.add((O.F(1,2),gamma[(2,)]),(O.F(1,2),gamma[(7,)]))
    n=O.scale(O.mul(e,k),O.F(1,2))
    opposite=O.scale(O.mul(e,ell),-1)
    h=O.comm(n,opposite)
    assert h=={(i,i):O.F(1 if i<16 else -1) for i in range(32)}
    assert O.comm(h,n)==O.scale(n,2)
    assert O.comm(h,opposite)==O.scale(opposite,-2)
    print(json.dumps({
        'schema':'p05-full32-nonminimal-metric-annihilator-slice-v1',
        'bound_first_r_receipt_sha256':digest,
        'literal_metric_radical_count':5,
        'spin_sl2_cartan_diagonal_radical_active':[1,-1],
        'homogeneous_euler_form_theta_degrees_forced_zero':[1,3],
        'their_spin_sl2_weights':[-6,-4],
        'annihilator_contains_radical_ideal_power':6,
        'simultaneously_satisfied_radical_ideal_power':7,
        'pure_radical_words_at_or_above_7':sum(comb(16,i) for i in range(7,17)),
        'pure_six_words':comb(16,6),
        'six_word_commutator_checked_monomials':checks,
        'six_word_generic_abstract_nonzero_cases':nonzero,
        'six_word_abstract_sharpness_witness_not_a_metric_evaluation':'R0...R5 theta0 theta1...theta5 = -1',
        'gauge_preimages_in_certified_charge_subset':'zero, since the charge words kill the raw metric polynomial',
        'scope':'Exact common solution on the stated charge relation subset only. No full annihilator or bar-free section claim.',
    },indent=2))


if __name__ == '__main__':
    main()
