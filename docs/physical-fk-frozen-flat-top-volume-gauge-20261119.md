# The pure top-volume flat three-form lifts on the full null shell

The unchanged frozen frame has an exact polynomial lift of **every pure
top-volume strict flat three-form**, with zero ordinary Riemann and no
lower literal three-form coefficients. This is one part of the strict
flat image on the reduced shell, not an independent off-shell matter
gauge arrow.

On the polynomial null shell, the pure top-volume flat three-form has the
form `A3 = Ω32 a(p)`, with both exterior multiplication by `p` and
contraction by `p` annihilating `a`. The polynomial Koszul calculation
gives `a(p) = p ∧ ι_p B(p)`. Thus the pure top-volume family is generated
by one constant 165-dimensional three-form donor in momentum degree two.
The anchor is the highest isotropic donor
`B = v1+ ∧ v2+ ∧ v4+` at `p = v4-`. Its nonzero target coefficient is
2 in the anchored three-form component `(1,3,8)`.

The finite Weyl inventory gives 322 source covariants: 318 frame and 4
scalar over momentum degrees 1 through 9. The full anchor has 7,010
literal three-form rows and 8,082 metric quotient rows. The highest
three-form row and the highest two metric bands depend only on the
21 degree-1 and degree-2 source covariants. Their ranks at 257 agree
with the independent characteristic-zero dimensions; the source basis
was then reconstructed and checked against every literal source
annihilator over the integers.

The leading calculation has **52 rows and 21 columns**. The 51 metric
rows have exact rank **2**. Adding the top three-form row raises the
rank to **3**. A characteristic-zero combination of source columns
0 and 1, with coefficients `i/3956480` and `i/15825920` respectively,
has zero leading metric quotient and top three-form coefficient 2.
The three-form row was reconstructed from paired split fields with
a modulus product larger than twice the integer numerator bound.
At 257, the Cartan bank agrees with the full Cartesian rotation and
the contraction agrees with an independent host route sum.

## Complete literal test

The same degree-1 and degree-2 source space is already sufficient when
**all 15,092 rows** are imposed. The exact normalized solution uses
only source columns 0, 1, and 3, with coefficients
`-23i/5139200`, `-23i/20556800`, and `96/365`, respectively.
The first two columns belong to the degree-1 frame and the third to
the degree-2 frame. No scale or deeper source covariant enters this
lift.

The RTX 4090 evaluated all 7,010 three-form rows at both embeddings
of six split primes. The integer reconstruction was unique under the
checked Gaussian numerator bound. Every recovered row matches a
separate mod-257 replay with rotation performed before form selection.
The 8,082 metric quotient rows were checked by exact integer
substitution. Multiplying the proposed solution by its common
denominator leaves exactly the target top coefficient and no other
residuals. A separate degree-3 solve also constructs all 31 additional
frame columns, although the lift does not need them.

## Why it is global

These are maps from the harmonic momentum tensor the constant
three-form donor to the literal source. In the simple frame ordered
`(4,2,1,3,5)`, the input pair is the highest weight
`(2,2,2,0,0)` in doubled Cartan coordinates and the lowest harmonic
momentum power. The [cyclic highest-times-lowest presentation](physical-fk-frozen-six-physical-anchor-packets-20261119.md#evaluation-at-opposite-weights)
makes evaluation injective and the checked simple-root annihilators
sufficient. Thus the source values used in the calculation extend to
polynomial covariants; no inverse momentum is used.

The stabilizer of the donor line has one open orbit on null momenta
that pair nontrivially with its isotropic three-plane, by the same
Witt decomposition argument as for the four-form donor. The literal
three-form and ordinary Riemann equalities extend from the anchor to
that orbit, then to the whole cone by polynomial density. The Spin
orbit of the donor spans the constant three-form space. Multiplication
by central momentum polynomials therefore produces all polynomial
pure top-volume flat three-forms.

For the generator assertion, set `E=p∧`, `I=ι_p`, and `q=p²`,
so `EI+IE=q`. If a polynomial representative satisfies
`Ea=Ia=0 mod q`, the exterior Koszul differential first gives
`a=qx+Ey`. Then `EIy=qz`; exactness gives `z=Ew` and
`Iy=qw+Et` for a scalar `t`. Applying `I` gives
`t=-Iw`, hence `I(y-Ew)=0`. The contraction Koszul
differential gives `y-Ew=IB`, so `a=EIB mod q`.
The converse follows from the same anticommutator. In degree 32
the strict null equations impose exactly these two conditions.

This does not settle the full flat module: lower radical degrees and
the coupled longitudinal three-form directions are distinct. It
also does not prolong a nonzero flat matter value to an off-shell
gauge arrow.

[Rank, witness, and replay inputs](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat-top-volume-gauge-20261119/).
