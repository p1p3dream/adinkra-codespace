# A strict flat model on the two-axis face of profile 20

This is a local **construction**, not a full quotient for the eleven
momenta. Use the sum-22 face and the conventions of
[NEUTRAL-WALL](NEUTRAL-WALL.md). Keep the seven transverse momenta p,
the sixteen neutral letters and the symmetry SL(2) times Spin(7).
The face generators are obtained by the eight ++ letters on the
(3,3) cubic. No incoming relation reduces this free neutral cover:
the quadratic generators have sum at most four, and the PBW words
can add at most sixteen. This sum bound remains true with transverse
momenta since they have sum zero. In the cubic cover use all eight
++ letters, no -- letters, and arbitrary neutral PBW words. The ++
letters anticommute among themselves and with the neutral letters
over the transverse ring. We retain only the eight-dimensional
generator A, dropping the optional 112. The generators are SL(2)
singlets.

Write e=(h1-h2)/2. On the neutral doublet write X(s), Y(s) of
weights -1, +1 respectively, s in the spinor eight A with invariant
symmetric pairing B. The neutral Clifford order H has zero XX and YY
brackets and mixed bracket proportional to B(t,g_p s), skew in
s,t. In particular X(s)^2 has **no** diagonal momentum term here.
The doublet SL(2) acts for every p and takes X to Y by the raising
operator E. At zero the 16 letters generate an exterior algebra.

## Map over the whole transverse ring

Let [r] denote the SL(2) type of highest weight r. Use the seven-form
i_t vol in the eight labels, via the metric, where vol is a fixed
unit volume. Send a generator t to the binary polynomial

    h(t)(a,b) = (a X + b Y)^(wedge 7) (i_t vol).

Here a wedge is evaluated by antisymmetrized multiplication. This
is a vector of H tensor [7], using the binary form action dual to
the doublet substitutions. Shift the coefficient parity by seven
relative to the input. Extend by **left H-linearity**. The formula
is equivariant; in particular SL(2) fixes the momentum ring itself.
Take the image as the quotient.

At zero, Y^8 h(t) reads the coefficient a^7, with the seven X
letters complementary to t. Therefore the entire e=8 image is an
eight T, and on it

    X(s) T(t) = B(s,t) c,

for a nonzero c (normalize using the common volume sign), killed
by all neutral letters. Indeed e=8 on the source uses exactly
the eight Y's. This realizes the first map on the highest face of
[mask 20](RAY19.md): 3111 at transverse height 3 has slice eight,
and only the 44 of 44+84 reaches transverse height 4, in a line.
Its map is nonzero by the highest projection onto that channel.

## Lower bound at zero

At e=8-k, 0 <= k <= 8, there are at least

    8 binom(8,k) + binom(8,k-1)

independent SL(2) highest vectors. All Y^(8-k) h(t) are highest
and independent by the k-fold Y test. For the second term take
each set I of 9-k occupied Y labels in an orthonormal basis, for
k >= 1. Choose s a basis label in I. The vector X(s) Y_I h(s) is
highest since replacing X(s) by Y(s) gives a repetition. It is
killed by k further Y's. On k-1 further Y's it gives c up to sign
on the complementary labels and zero on every other basis word.
This proves independence from the first family and within the
second. Multiplying by 9-k and summing gives 11264.

## Upper bound away from zero

At generic transverse momentum the algebra is the matrix algebra
of a 256-dimensional simple F0 (extend the field if needed).
Its SL(2) highest type is [4] once, then [3] eight times: polarize
on the eight Y modes, with weights -4+j on exterior degree j.
Strip the left matrix units from the map. The multiplicity map is

    F0* tensor A -> F0* tensor [7].

The target has no SL(2) type below [3], and [3] occurs there
just once by coupling [4] with [7]. The source has no type above
[4], with [4] eight times. The rank is thus at most 4 + (5 times 8) = 44. The original rank is at most
256 times 44 = 11264. This equals the lower bound at zero.
A unit minor and vanishing of all larger minors over the fraction
field give split constant rank over the transverse local ring.
The image is free there and its vertex is the image computed above.

Thus even strict flatness on this entire face is compatible with
the scalar first map. It says nothing about joining different faces,
the other 16 letters, extension in the remaining momentum directions,
or the wave test of an actual quotient. For a necessary whole-group
price see [WHOLE19](WHOLE19.md).
