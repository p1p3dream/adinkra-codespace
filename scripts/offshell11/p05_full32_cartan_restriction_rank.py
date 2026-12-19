"""Small exact bounds for Cartan restriction on fields before Euler equations."""
import json
from fractions import Fraction
from itertools import combinations
from math import comb, prod


def cartan(k):
    # Doubled rho and highest weight k*omega5 for B5.
    r = (9, 7, 5, 3, 1)
    a = tuple(x+k for x in r)
    dim = prod(Fraction(x, y) for x, y in zip(a, r)) * prod(
        Fraction(a[i]**2-a[j]**2, r[i]**2-r[j]**2)
        for i, j in combinations(range(5), 2))
    assert dim.denominator == 1
    return int(dim)


A2, A3 = comb(33, 2)-11, comb(34, 3)-11*32
B2, B3 = cartan(2), cartan(3)
assert (A2, A3, B2, B3) == (517, 5632, 462, 4224)
print(json.dumps({
    'theta_factor': 2**32,
    'gravitational_lambda_dimensions_2_3': [A2, A3],
    'cartan_lambda_dimensions_2_3': [B2, B3],
    'field_quotient_target_lower_bound_in_theta_units': B3-B2,
    'field_quotient_kernel_lower_bound_in_theta_units': A3-A2-B3,
}, indent=2))
