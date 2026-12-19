# One invariant in count zero forces 220 compact directions

Use the null radical volume and K of [NULL-VOLUME](NULL-VOLUME.md).
If the image of W0 of [STABLE-END](STABLE-END.md) survives, then,
as a Spin(9) character,

    K >= 1 + V + Sym^2 V + Sym^3 V,

where V is the nine-vector. The right side has dimension 220.
An independent image of the wave W costs a further singlet in K.
In particular the first condition holds for [profile 20](RAY19.md).
This concerns the discarded quotient, not an assertion of 220 waves.

## Translation filtration

In the radical socle of the free cubic cover the active theta letters
all have upper height. The nine commuting null translations E_v thus
act only on the cubic coefficient: replace a radical spinor variable
by its active partner via g_v, up to a common nonzero factor fixed to
one here. This is the off-Levi vector action in the spinor splitting;
it also follows by commuting E_v through active charges (the resulting
radical charge kills the socle) from the filled active theta form.
The action descends through incoming gauge. On this cover count j is
radical lambda degree. E_v decreases j by one.

The free socle surjects onto Omega C_null by applying the volume to
a lift of any preimage. Strip the active matrix units and pull K*
back to the dual of the cover multiplicity. Select an invariant in
K* detecting W0 by compact semisimplicity. Its component in count zero
is unique up to scale: it identifies the cubic Z with the Z in F
and kills B. It can have higher count components. On the dual, each
translation increases count by one. Thus the leading readings of
its j-fold translates are obtained using just this count-zero component.
No count grading of C or of the quotient map is needed.

## Polarized third reading

Three translations in a single direction applied on the cubic send
the all-radical variables to the all-active ones by six times the
cubic substitution g_v. For a real unit vector, g_v is a lift of the
rotation which fixes v and reverses its orthogonal complement, up
to a constant sign (use the product of the other eight gammas).
It preserves the Z type. Identify Z with vector-spinors z satisfying
sum g_i z_i=0. By covariance on the unit sphere and homogeneity the
third reading on the radial Z, up to a common scalar, is

    A(v) z |_i = 2 v_i g_v z_v - (v,v) g_v z_i,    z_v=sum v_i z_i.

It is injective after polarization as a map on Sym^3 V = 156 + 9:

* For a nonzero complex null v choose z_v with g_v z_v nonzero.
  The value z_v is arbitrary: first assign it using a vector pairing
  to one with v, then correct the gamma trace along a nonnull
  perpendicular axis with invertible gamma. Hence A(v) is nonzero.
  The cube of a null vector is tracefree, detecting 156.
* The Laplacian reads 4 g_i z_v - 18 g_v z_i. For unit v choose a
  nonzero gamma-traceless z with z_v=0 (already two perpendicular
  slots suffice). This detects the 9.

The two irreducibles occur once, so these tests suffice. A lower
degree kernel would remain zero after multiplying by a fixed nonzero
vector to reach degree three, impossible in a polynomial algebra.
Thus the four degrees inject and are independent by leading count.
The translates of positive order annihilate W since E kills it.
If its image is independent of W0, choose the starting functional
to annihilate W as well. A compact functional detecting W is then
an extra singlet. In particular the three compact invariants available
in [WAVE3](WAVE3.md) would all be used in this case. A third direction
here is the trace of the order-two translation family, not a second
copy of the physical wave.

## Cost in profile 20

Apply the normal restriction theorem to these 220 directions. The
two top layers alone cost 486267. After their removal the remaining
Spin(10) packages must still supply, on restriction to Spin(9),

    1111, 2000, 2200, 2220, 2222, two 3111, 3311, 4200, 4220.

These are actual deficits of the known subcharacter, not assertions
that no other types occur. The [reader](ten_boostvolume.rs) folds
the six summands (scalar twice, vector twice, 44 and 156) times F.
Interlacing over all available packages gives at least 1120 from
the spinorial part (3311) and at least 945 separately from the
integral part (4220), without charging the other deficits.
Thus D >= **488332** ([log](ten_boostvolume.log)). The theorem
does not require a numerical search or a conjecture that the charge
action is free over all 32 letters.
