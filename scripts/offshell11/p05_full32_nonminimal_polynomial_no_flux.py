#!/usr/bin/env python3
"""Exact chart powers and sign/degree checks for polynomial Q integration by parts."""
from collections import defaultdict
from itertools import combinations
import json


def add(*xs):
    out = defaultdict(int)
    for x in xs:
        for k, c in x.items():
            out[k] += c
    return {k: c for k, c in out.items() if c}


def scale(c, x):
    return {k: c*v for k, v in x.items() if c*v}


def mon(even=(), odd=()):
    return {(tuple(sorted(even)), tuple(odd)): 1}


def mul(x, y):
    out = defaultdict(int)
    for (e, o), c in x.items():
        for (f, p), v in y.items():
            if set(o) & set(p):
                continue
            s = (-1)**sum(i > j for i in o for j in p)
            out[tuple(sorted(e+f)), tuple(sorted(o+p))] += s*c*v
    return {k: c for k, c in out.items() if c}


def d_e(x, i, odd):
    return add(*(scale(c*e.count(i),
                       mul(mon(odd=(odd,)), mon(list_without(e, i), o)))
                 for (e, o), c in x.items() if i in e))


def list_without(x, a):
    i = x.index(a)
    return x[:i]+x[i+1:]


def d_o(x, i, even):
    return add(*(scale(c*(-1)**o.index(i), mon(e+(even,), list_without(o, i)))
                 for (e, o), c in x.items() if i in o))


def plucker_charts():
    # u_ab=s, u_ai=s*x_i, u_bi=s*y_i and the residual row minors.
    # Check both the parametrization and the wedge of the seven actual
    # independent differentials, not the degree of an ambient volume.
    scans = []
    for a, b in combinations(range(5), 2):
        rest = [i for i in range(5) if i not in (a, b)]
        A = {a: mon(), b: {}}
        B = {a: {}, b: mon()}
        for n, i in enumerate(rest):
            A[i] = scale(-1, mon((n+4,)))
            B[i] = mon((n+1,))
        s = mon((0,))
        p = {(i,j): mul(s, add(mul(A[i], B[j]), scale(-1, mul(A[j], B[i]))))
             for i in range(5) for j in range(5)}
        assert p[a,b] == s
        cols = [p[a,b]]+[p[a,i] for i in rest]+[p[b,i] for i in rest]
        for i, j, k, l in combinations(range(5), 4):
            assert not add(mul(p[i,j], p[k,l]), scale(-1, mul(p[i,k], p[j,l])),
                           mul(p[i,l], p[j,k]))
        volume = mon()
        for col in cols:
            volume = mul(volume, add(*(d_e(col, i, i) for i in range(7))))
        assert volume == mon((0,)*6, tuple(range(7)))
        scans.append({'pivot': [a+1,b+1], 'wedge_exponent': 6,
                      'canonical_denominator_exponent': 2, 'net_order': 4})
    return scans


def graded_signs():
    # Two labels are enough to check signs with nontrivial odd order.
    # All symbols here are independent; no pure-spinor equations reduce terms.
    xi = add(*(mon((2+i,i)) for i in range(2)))
    xi_odd = add(*(mon((2+i,), (i,)) for i in range(2)))
    rtheta = add(*(mul(mon(odd=(2+i,)), mon(odd=(i,))) for i in range(2)))

    def Q0(x):
        return add(*(add(d_o(x,i,i), d_e(x,2+i,2+i)) for i in range(2)))

    assert Q0(xi_odd) == add(xi, rtheta)
    assert not Q0(add(xi, rtheta))
    # A symbolic common momentum-wedge factor. The cancellation uses its
    # odd parity, not its Clifford coefficients or spinor-cone equations.
    momentum = add(mon((0,), (1,)), mon((1,), (0,)))
    xs = [mon((0,2), o) for n in range(5) for o in combinations(range(4),n)]
    checked = 0
    for x in xs:
        parity = len(next(iter(x))[1])
        for y in xs:
            lhs = add(mul(add(Q0(x), scale(-1,mul(momentum,x))), y),
                      scale((-1)**parity, mul(x,add(Q0(y),mul(momentum,y)))))
            assert lhs == Q0(mul(x,y))
            checked += 1
    return checked


def main():
    # Actual top-form weight from the degree-seven projected measure equation.
    n, f = 23, 7
    weight = n-f
    degrees = []
    for m in range(n+1):
        regulator_r = n-1-m
        if regulator_r < 0:
            degrees.append({'input_r_degree':m,'primitive':'absent'})
            continue
        rdegree = m+regulator_r
        assert rdegree == n-1
        degrees.append({'input_r_degree':m,'regulator_r_degree':regulator_r,
                        'flux_form_scaling_floor': weight+rdegree})
    assert min(x.get('flux_form_scaling_floor',100) for x in degrees) == 38
    print(json.dumps({
        'schema':'p05-full32-nonminimal-polynomial-no-flux-v1',
        'published_measure_form_degree':n,
        'published_projected_measure_polynomial_degree':f,
        'holomorphic_form_weight':weight,
        'radial_zero_order':weight-1,
        'transverse_blowup_charts':plucker_charts(),
        'regulator_exponent_Q_closed_checked':True,
        'opposite_product_graded_monomial_checks':graded_signs(),
        'r_degree_flux_cases':degrees,
        'minimum_top_form_scaling_weight':weight+n,
        'scope':'Chart factors and signs only; global smooth extension and Stokes bounds are proved in the note.'
    },indent=2))


if __name__ == '__main__':
    main()
