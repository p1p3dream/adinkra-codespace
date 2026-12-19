# A height-13 spinor and the two-form channel

Continue [FREE-63467](FREE-63467.md) at the origin in
characteristic zero. Let X,Y be the lowering and raising halves,
D=Y^t on the indexed dual; S is the Spin(9) spinor, G_j the
j-forms on the nine-vector V. Heights are doubled first weights.

## No spare loss

For **every** S multiplicity space at height at least 13 on
the indexed dual, restriction of D to G2 in S times S is
injective on multiplicities. This is not injectivity of each
individual letter.

Indeed if a copy misses G2, its D descendants are a quotient
of the exterior module on S with that copy as generators,
modulo the ideal of the G2 relations at length one. At length
ten this quotient vanishes: the [degree reader](ten_spin_degree.rs)
wedges the 36 relations with nine letters and the
[log](ten_spin_degree.log) has zero remaining on all 2597
dominant columns modulo 65521. A nonzero rational quotient
would have a dominant weight. This also kills every longer word.

To see why this suffices even without primitivity, take the
Spin-equivariant head lifts of [SEVEN-LEVI](SEVEN-LEVI.md).
Their charge words span at the vertex; all head heights are
at most three. In transposed order only D lowers and X^t
raises. Reorder to apply the D letters first: strict vertex
brackets give only signs. For a reading from height h down to
a head there must be at least h-3 D letters. No grading by
word length is used. The ten-letter vanishing kills every
reading, so the copy is zero.

In [FOUR-PATHS](FOUR-PATHS.md) this removes the entire loss e.
At m=15 all b spinors of W2* give independent G2 copies
annihilating X M, where M=X W1: Y X M lies in P=Alt3 S with
no S. Three forward G2 were detected there. Thus

    raw12(G2) + u1 + u3 >= 3 + b,   b=raw13(S)+1.

Here and below use the single S top, W1 forms only, and
L=023, R=0234, P'=D R of [G4-15](G4-15.md).
The previous four-path and commutator arguments are not
needed for this strengthening.

## Vector spares with arbitrary scalar spares

When u2=u3=2 and u4=1, all spares are scalars and vectors.
We claim actual W2(Z) >= 4 + 2u1, Z=3111. There are two
mixed paths and a pure Z on each side as in G4-15. Moreover
P' has exactly one Z: Alt2 S times S has two, but the forbidden
inner G1 channel is not symmetric in the two exterior letters.
For instance the [swap Gram](ten_flip77_z.log) entry -7
between orthogonal paths 1 and 2 is nonzero. Thus passing to
the alternating quotient with the inner relation removes at
least one Z; R3 supplies one by [SEVEN-77](SEVEN-77.md).

Apply the dual vector test of G4-15 to any nonzero vector
multiplicity line. Its Z image cannot be in P': the two mask
readings force literal absence and hence loss of the mandatory
4200 hook. This gives u1 independent dual gains modulo P'.
On a forward line, a Z image in P must vanish by the same
4222 square test as there. An S-only image then has all its
sixteen vectors killed by X, by the even Clifford commutant
argument. The image cannot be zero by exactness at a real
unit label q, since this vector spare is outside L.

Every such cycle would be an X(q)-boundary from Ann(R):
indeed Y applied to a preimage gives a top vector killed by
X(q), impossible by the differentiated square. But X(q)L
has no S component. For the Spin(7) stabilizer of q,
S=1+7+8 and V=1+8. No number of V and scalar spares
can supply the 7. Thus the forward gain is also u1.
The mixed rank still factors through the annihilator modulo
the enlarged pure spaces as in G4-15. This covers
[63535](ten_wall63535.log) and [63667](ten_wall63667.log).

## A vector and a three-form

At [63628](ten_wall63628.log), u=(2,1,2,3,1). The actual
W2 counts at S,Z,W=3311 are 6,6,6. The respective base costs
are 4,4,5 by G4-15 and [RHO15](RHO15.md) (on W: two mixed,
one forward and two dual). The spares V,G3 both feed S,Z;
only G3 feeds W. The nonzero loops cost 2,2,1 respectively
over the two sides. Thus all prices are tight.

Take reduced kernels modulo P and P'. Relations lift to
literal zeros by subtracting tensors on L and R as in
[SEVEN-SPARE-LIFT](SEVEN-SPARE-LIFT.md). Each kernel is
therefore the exact annihilator of the opposite kernel for
the invertible species-diagonal loop pairing. At W one side
misses the G3 spare. Along the W-Z edge this removes the G3
component of the opposite Z kernel, so the same side misses
the pure G3 line at Z by the loop. The dual cannot do this
by the SEVEN-77 length-eleven hole bound. Hence the forward
Z kernel contains G3, and the dual Z kernel is pure V,
also impossible by the vector test. The forward Z kernel is
full. The S-Z edge on both species then forces a zero dual
S kernel and a full forward S kernel. The vector spare now
has no forward S (P contains none) and its Z lies in P,
so the square kills that too. This contradicts exactness.

The [packed search](ten_p15mult.rs) gives [63903](ten_p15mult.log)
as the next price. The vector formula is applied only when
the spare forms of degrees two through four are absent.
