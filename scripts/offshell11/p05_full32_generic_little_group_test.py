"""Exact dimension obstruction for unrestricted geometric non-null fibres."""
import json
from fractions import Fraction
from math import comb, prod
from pathlib import Path

root = Path(__file__).resolve().parents[2]
p05 = root / "docs/11d-offshell-work/P05"
old = json.loads((p05 / "p05_full32_cartan_restriction_rank-20261203.json").read_text())
# No linear syzygies of the eleven vector quadrics in ordinary degree three.
A = [comb(31+j, j) - 11*comb(31+j-2, j-2) for j in (2, 3)]
def cartan(j):
    # B5 Weyl dimension for j times the spin highest weight.
    u = [9, 7, 5, 3, 1]
    return prod(Fraction(x+j,x) for x in u)*prod(
        Fraction(x+y+2*j,x+y) for i,x in enumerate(u) for y in u[i+1:])
B = [int(cartan(j)) for j in (2,3)]
assert all(cartan(j).denominator == 1 for j in (2,3))
assert A == old["gravitational_lambda_dimensions_2_3"]
assert B == old["cartan_lambda_dimensions_2_3"]
I = [x-y for x,y in zip(A,B)]
theta, oscillator = 2**32, 2**16
assert theta == old["theta_factor"]
def central_test(r):
    g, f = r
    assert f % 2 == 0
    # A coefficient half and its complementary half have equal dimension.
    # Quotienting all gauge directions can cost at most g theta units on either side.
    low = f//2 - g
    assert low > 0
    return dict(gauge_coefficient_dimension=g, field_coefficient_dimension=f,
                each_central_half_before_gauge=f//2,
                image_and_codimension_lower_bound_in_theta_units=low,
                image_and_codimension_lower_bound_in_oscillator_copies=low*theta//oscillator)
print(json.dumps({"ordinary_field_quotient":central_test(A),
                  "Cartan_ideal_field_quotient":central_test(I)},indent=2))
