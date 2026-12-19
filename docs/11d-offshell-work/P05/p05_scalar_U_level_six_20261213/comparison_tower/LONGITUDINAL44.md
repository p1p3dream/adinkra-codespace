# A longitudinal Clifford obstruction in the 44

Use [FREE-DELETION](FREE-DELETION.md). This argument uses the
strict action on a free momentum germ, not homology or an assumption
of closure modulo equations. Heights are doubled. V is the
transverse nine-vector, S its spinor, Gi the i-forms and H1 the
44-dimensional traceless symmetric square of V.

## The ray and the vector channel

Restrict the actual quotient to the longitudinal null line with
active half X. Normalize its parameter s by Q(a)^2=s(a,a), for
Q the restricted lowering charge. Choose a Spin(9) and boost
equivariant frame lifting the vertex, by splitting at each finite
jet, compatibly by reductivity. The coefficient of s^j in Q
shifts height by -1+2j: the constant letter has height -1,
its square has height -2 and the longitudinal coordinate
compensates two units. In particular Q on the top is exactly X.
No grading by word length is used.

At m=15 the top is a spinor z, and the G4 projection of its
first forward action vanishes by [RHO15](RHO15.md). We remove
the optional G1 even if vector slots exist. Over a Laurent
extension put Gamma=Q/sqrt(s) and choose orthonormal bases.
For the symmetric, square-positive 16 by 16 transverse gammas g_i,

    Gamma_a z_b + Gamma_b z_a = 2 delta_ab c + 2 sum_i (g_i)_ab v_i.

Here c and v absorb the normalization. This is the full symmetric
part since Sym2 S=G0+G1+G4. Trace and contraction with Gamma_a
give sum_a Gamma_a z_a=16 c and

    18 z_b = 18 Gamma_b c + 2 sum_i Gamma(g_i b) v_i.

Contract instead with (g_j)_ab. The result is
16 v_j=sum_b Gamma(g_j b) z_b. On substitution the c term
vanishes by symmetry and trace zero. The matrix of the
remaining contraction before division by 9 has entries

    sum_b Gamma(g_j b) Gamma(g_i b)
      = 16 delta_ji + 2 sum_{a<d} (g_j g_i)_ad Gamma_a Gamma_d
      = 16 delta_ji + 8 T_ji             (off-diagonal sum only).

T is the vector times Clifford-spin tensor Casimir, up to an
overall sign: rotations act on S by g_j g_i/2, and their spin
lift on the Clifford simple is one quarter of the indicated
a<d sum. Thus 128 v=8 T v. In the compact form the norm of T
is at most sqrt(8 times 18)=12 by Cauchy-Schwarz on the two
lists of infinitesimal actions. Indeed the vector Casimir is 8,
and the Clifford simple branches as 44+84+128 with Casimir
18 on all three. Directly, each squared skew lift has scalar part
-8/16, and its remaining part has grade four. Summing the 36
negative squares gives scalar 18 since Alt4 S has no invariant.
This uses only the Clifford factor, never the action on its
multiplicity. Consequently v=0. Vanishing descends to the
original ray by freeness.

Return to the unscaled frame. With c0 the nonzero scalar in L,

    Q(q) z(q) = (q,q)c0,       Q(q)c0 = s z(q).

Apply the square first for nonisotropic q, then use linearity.

## An invertible four-letter element

Fix a unit vector in V. Then S=A+B with A,B the half-spin
eights of Spin(8). In Alt4 S the only invariant is the pairing
between Alt2 A and Alt2 B, both adjoints. The pure fourth
powers have no invariant, nor do the 3+1 terms by triality.
In the [Alt4 decomposition](ten_alt4_price.log) only H1 has a
fixed vector by interlacing. Thus the paired element lies in H1.

On the Clifford simple this element acts up to nonzero scale
by the cross Casimir: the two factors act on separate Clifford
eights, and the degree-two elements are the spin lifts of the
same rotation basis. There are no cross contractions since
A and B are orthogonal. By triality the product module is
(8v+8c) tensor (8v+8s). Each factor has Casimir 7. The diagonal
types are 1,28,35v from the equal pair, and 8+56 from each
unequal pair. Their Casimirs are respectively 0,12,16,7,15.
None is 14. Thus this single H1 element acts invertibly on
**every** Clifford module after inverting s.

[Integer construction](ten_cl44.rs), [receipt](ten_cl44.log):
binary signed permutation generators, chirality split, four
times the infinitesimal spin lifts and their tensor products.
Both partial Casimirs are 112/16. All 28 diagonal commutators
vanish; removing one term breaks twelve. The Newton traces and
the degree-five annihilator on every matrix entry give scaled
eigenvalues 112,16,-16,56,-8 with multiplicities 1,28,35,24,168.
This is an abstract Clifford-simple calculation, not the
physical 256-state wave calculation.

## The forced vertex image

At m=15 assume W1 at height 14 has no H1. If X^3 on the top
missed H1, its antisymmetrized product with z in the fourth
slot, restricted to H1 in Alt4 S, would be identically zero
along the ray. Indeed order zero is the alleged miss, order
one lands at 14 with no H1, and higher orders exceed the top.
But replacing z(q) by Q(q)c0/s identifies that product with
the alternating four-letter Clifford element on c0 divided
by s. Antisymmetrization removes all metric contractions.
This contradicts invertibility. Thus X^3 on the spinor top
must contain H1. This is a ray argument, not a deduction from
the projected first jet: [Alt5](ten_alt5_price.log) does contain
both 3111 and 3311.

At m=16 with scalar top and no H1 at 14, apply the four-letter
element directly to the top. Order two lands back in the scalar,
not H1. Thus the fourth image contains H1. The same proof on the
indexed dual uses the opposite longitudinal ray and transposed
raising letters, reversing the height convention; an overall
sign of the square is absorbed in the ray parameter.

