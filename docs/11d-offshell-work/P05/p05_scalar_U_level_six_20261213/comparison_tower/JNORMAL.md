# J plus a finite 1408 line: the baseline is a lower bound

Use the ordinary, characteristic-zero discarded-image hypotheses of
[MIXED](MIXED.md) and the homogeneous weight-two inventory [ORDER2](ORDER2.md).
[JLOW](JLOW.md) covers J with **each** of 28512, 45056, 91520,
160160, 3520 and 5280, including enlargements. For the other reductions
see [JLINKS](JLINKS.md). Here the list is exactly J and H(t)=U+tV
in the stored first and second 1408 coordinates. In particular no
other output is imposed when taking lower bounds.

Write X for the generic kernel on multiplicities after incoming gauge,
F for the 65536-dimensional factor, G for the Cartan differential, and
E for the 29 signed constituents (with their multiplicities) of
[PENCIL](PENCIL.md), of total dimension 68804. Then

    X = E + 2 trivial + Z,     0 <= Z <= ker(G,H(t)) on nontrivial types.

At the trivial type the latter upper bound must be decreased by 2.
This is a character statement, not an assertion of a canonical section.

Indeed on ker J at each of the 19 sign-paired E positions use the
[JLINKS section](jlink.log). Its dimension n is k+e with k the
[G kernel multiplicity](g_char.txt), e the extra multiplicity from E.
The [exact horizontal reduction](slopes36960/src/bin/jnormal.rs)
on [paired rows](jlow.log) gives rank k both for U and for the
horizontal matrix [V U] ([all d=loss=0](jnormal.log)). Thus the rank
of U+tV is at most k for *all* t. This direction needs complete probes:
the same four simple words per anchor read the two pairs of D5 types
3311(+/-1) and 3111(+/-1); see [MIXED-LOW](MIXED-LOW.md) for the
12+64=76 truncated dimension and 72-dimensional raised span, matched
in jlow.log. In particular no untested output component is assumed zero.

At zero weight k=4; the target has multiplicity two by the restriction
above and the [F character](one_flip.log), one of each 3311 sign and
no 3111. This gives the other two forced copies. Conversely G on the
kernel has image bounded by E. Subtracting the forced character gives
the asserted bounds. At t=0 the [G rank table](g_rank.log), residual
column 7 counted from zero, is zero except for two trivial copies.
So Z=0 there and generically by minors. This does not infer a rational
rank drop from a modular one.

If the image is free, the vertex kernel M0 in N0 has restriction
F X + Res(55+32+1). For Z=0 its B5 multiplicities are nonnegative;
[the baseline](jbase.log) requires 14 scalars, 17 spinors, three
vectors and one adjoint. These are totals, not per-theta requirements.
The [reader](jexcess.rs) inverts interlacing and checks used prices
by a separate alternant. For the literal t=63 the B5 row (8,6,6,4,0)
has baseline zero: the -1 and +1 prices on 33333 and 53311 cancel.
Of the [32 intersection positions](g_joint.log) the only possible
positive increments are one each on 73111 and 82200. At (10,2,2,0,0)
and (11,3,1,1,1), outside E, the [exact lower bounds](last63.log)
for the smaller kernel with G,D,H(63) are 2 and 1. They transfer
since J factors through G. Thus the multiplicity is at most
1+1-2-1 = -1 [log](jexcess.log). This excludes the literal point.
An [independent section control](slopes36960/src/bin/j63audit.rs)
at 33333 checks all 98 rows, a nonzero G read and sign mutations
[log](j63audit.log). Do not substitute this one witness for the
horizontal proof, or identify the literal point with its residue disc.
