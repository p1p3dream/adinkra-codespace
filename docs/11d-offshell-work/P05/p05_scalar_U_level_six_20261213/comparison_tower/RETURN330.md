# At D=330 a two-letter return cannot be visible in depth two

Use the local and character assumptions of [SPIN12-GATE](SPIN12-GATE.md).
At equality the generic multiplicity is twice the restricted three-form.
There is **no such graded free quotient**. Without the grading there is
a more restrictive necessary condition below.

## The scalar return is nonzero

The [axis computation](ten_axis.rs) sorts the Clifford simple by exterior
length and folds with the two copies of 45+120. The [first row](ten_axis.log)
is the Spin(10) singlet: the centered number operator has eigenvalues
-6 and 6 each twice. Indeed exterior square of the half-spinor is 120,
as is its dual at 14, accounting for all four. At the vertex the four
come from two scalars and two copies of the traceless symmetric fourth
power (80000). The complete B5 inventory is [twice this list](ten_shapes.log);
in particular **no vector** is present.

Along a unit axis v, f(tv)^2=36t² on this singlet space by generic
Clifford diagonalization and regularity. If f0=f(0) killed the scalars,
then f(tv) applied to any scalar in an equivariant frame would start
at order at least two, since its first derivative has vector type.
Applying f(tv) again, the scalar projection at order two would vanish,
because f0 cannot project anything to a scalar. Contradiction. Therefore
on the two scalars f0 is a single nilpotent pair.

## Depth constraints, including a possible jump

Use the J-adic filtration of TEN-GATE. Let psi be a scalar functional
detecting the deeper scalar, phi=f0* psi the shallower functional.
Here and below a functional has depth k when it kills J^(k+1) M
and is nonzero on J^k M. The two depths l < k differ by at least two:
the scalar line in the image of f0 is deeper, by nilpotence and
f0 in J². Both spinors are needed one step before the two scalars.
Thus k >= 9 by the last-scalar argument in TEN-GATE.

The leading form of phi is primitive. Its three-slot test needs the
1408 and 3520, at depth l-3. Moreover **each of these types occurs
twice away from the head**. Indeed in the dual apply three letters to
phi, projecting to one of these types. This is nonzero by the triple
test, and is f0* times the same projection from psi, by commutation.
Both copies are independent even after restriction to JM: the first
is nonzero there since l >= 5 and the second maps to it under the
nilpotent f0*. Restriction is legitimate because JM is stable under f0.
Since there are only two of each, the head is just Y=4224.

Consequently l is 5 or 11. If k=l+2 the only possibility is (11,13);
otherwise the deeper leading form is primitive since there is no scalar
at k-2. Its only possibility is (l,k)=(5,11). In either case a
primitive 4224 scalar at length eleven forces 17160 and 37752 at
depth one by [TEN-CASIMIR](TEN-CASIMIR.md). Thus 28314 cannot occur
there: 17160+37752+28314=83226 exceeds 8·4224+128·330=76032.
The 462 and 47190 are absent even from M. Hence the only possible
first-layer channels in S tensor Y are

    4290, 17160, 37752.

## Exact antisymmetry test

In gr M the two-letter map from Y back to a 4224 must factor through
these three channels. Use the skew spin pairing to read it as

    (t,s,y) -> (J_spin(t,-) tensor id) P(s tensor y).

By the multiplicity-one spinor shifts P is a linear combination of
the projectors to those channels. In channel order 462,4290,17160,
37752,47190,28314 use the split Casimir L=C_total-C_S-C_Y in the
fourfold normalization of TEN-CASIMIR. The eigenvalues are

    -130, -82, -42, -10, 14, 30.

Take the projector numerators product over all other roots of
(L-root). Denominators are nonzero and can be absorbed in the unknown
coefficients. Realize Y as the Cartan cube inside Sym³ S. In the
five-bit spin basis take y=e31³; use s=e0,t=e_b and read the
commutative monomial e_b e31². Require the diagonal for b=0 and
the sum with s,t exchanged for b=7,15 to vanish. After nonzero row
divisions this gives

     63  -77  -45
     -7    0   -8
    147   77   45

with determinant 129360. Thus the entire two-letter return in gr M
is zero. [First evaluation](ten_return.rs) sums the 55 rotation
products on each spinor pair with coefficient -2 times the metric
signs. It checks the annihilating polynomial and symmetric identity
control [log](ten_return.log). [Independent evaluation](ten_return_check.rs)
works on ordered slots before symmetrizing and uses 11 minus the square
of the contracted gamma pair on each slot, expanding directly in
creators and annihilators [log](ten_return_check.log). These agree by
the Clifford relations. No momentum or wave probes are used.

In particular f0 raises filtration by at least four: it sends generators
past depth two, depth three has the wrong central sign, and f0 commutes
with all charges. This contradicts k-l=2. For a graded quotient the
J filtration is split by charge length and f0 is exactly homogeneous
of length two, so equality D=330 is impossible.

Without grading only (5,11) survives. The other 4224 must be the image
of Y under f0 and lie at depth 4 or 6, since a shift larger than six
would also contradict the scalar pair. The actual two-letter return
must then use 28314 as an intermediate, by the same three rows applied
to the actual maps. This is a necessary higher-filtration contribution,
not evidence of existence.
