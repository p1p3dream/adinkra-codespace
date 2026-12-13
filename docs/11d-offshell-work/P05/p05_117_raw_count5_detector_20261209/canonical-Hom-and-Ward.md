# Exact source qualification and lowest-boost regularity criterion

## Compact action on formal transport

The immutable SQPGATE1 Clifford archive has SHA
`330f5339e144d2917a87b34aecdf0d179c153a935103ebf2e6a5f99b0c4caa0b`.
In its normalized ambient frame write
(L(a,b)v=(a\cdot v)b-(b\cdot v)a). The four chronological negative
roots of the Schur bridge act as (4L(3,7),4L(4,8),4L(5,9),8L(0,10)).
The [independent executable](src/bin/derivative-audit.rs) first
identifies these in the 36-generator compact span via the physical
active charge block, then rechecks both charge label blocks over
the exact integers. The [v2 table](derivative-audit-v2.json) records
every signed derivative-label move, with separate exact vector
and Clifford commutators. The [producer action](../p05_117_marked_morita_trace_bridge_20261209)
can use these moves in addition to the exterior one-bit replacement
on the creator mask and the compact action on active mask (w).

In the actual production TSV, (d=-1) is the compact sentinel,
and (d=0,\ldots,8) index (x_0=e_0),
(x_{1+2j}=e_{2+j}/2+e_{7+j}),
(x_{2+2j}=e_{2+j}/2-e_{7+j}), (j=0,\ldots,3).
The inverse geometry map reconstructs the two summands as
(H(w)) and (L(x_d,n)H(w)), respectively. If (G) is one of
the four compact generators, (Gn=Gp=0) and
$$
 G(L(x,n)H(w))=L(Gx,n)H(w)+L(x,n)H(Gw).
$$
The compact summand also transforms by just (H(Gw)).
The Clifford (p)-eigenspace and signed center are preserved.
There is no direct-to-derivative or derivative-to-direct
mixing. On a tensor, (G) additionally acts on the creator
wedge via its signed one-bit replacement on each factor;
the sheet epsilon does not change. This is equality after
inverse geometry. Different formal preimages of one geometry
vector need not have identical sparse tuples if the inverse
map has a kernel. On the particular pure equal-rail symbol,
only the unchanged compact sentinel is present.

## Exact source Hom inclusion

Fix the reference spin group (D_5) and its compact (B_4)
subgroup. For each sheet and odd creator grade (j), the target
is (\Lambda^j S_{16}\otimes R_{560}). Every highest first
coordinate there is bounded by
(min(j,16-j)/2+3/2\le5): a half-spin has eight weights of
each first-coordinate sign and a two-form has at most one
positive first vector weight. The 560 lies in a two-form
times half-spin. This does not depend on choosing a
particular chirality.

For the lowest compact type (\tau_{84}=(1,1,1,0)),
orthogonal interlacing forces the (D_5) highest weights
((a,1,1,b,0)) with (1\le a\le5) and (b=0,1).
For (\tau_{44}=(2,0,0,0)), it forces
((a,b,0,0,0)) with (2\le a\le5) and (b=0,1,2).
The actual [181545](../p05_117_fourth_excited84_marked_frame_20261209/marked-vstar.json)
and [91960](../p05_117_third_excited44_marked_frame_20261209/marked.json)
exact marked atlases contain nonzero projections onto every
branch in the respective lists. The two restriction steps
are multiplicity-free, even though a target (D_5) type may occur
more than once. In the nu-isotypic target
(V_\nu\otimes M_\nu), its compact highest (\tau) subspace
is exactly the compact highest line of (V_\nu) tensored with
(M_\nu). A (D_5)-map from the source (V_\nu) can therefore
assign arbitrary values in this subspace to the nonzero marked
source projection. This identifies the evaluated source Hom
image with **all** compact-highest (\tau) vectors in the target.
Solvability of the resulting linear equations descends to
(\mathbb Q(c)) even if one makes the isotypic argument over
a splitting extension.

The canonical expression is such a vector. The exterior Clifford
tensor is the coefficient tensor of the equivariant map
(\Lambda^j S\to\mathrm{End}(S_{\rm left})): the invariant metric
duals are (h_i e_{15-i}), and their reordering contributes
((-1)^{j(j-1)/2}). The antisymmetrized Clifford product is equivariant
by the commutator derivation rule and takes an even highest input
to the odd active 128 when (j) is odd. The scalar
((-1/16)^{(j-1)/2}) and the shared sheet coefficient do not alter
equivariance of a grade/rail. [canonical-hom.json](canonical-hom.json)
checks the compact Clifford commutators, exact metric invariance,
and complete interlacing inventory against both marked atlases.
No prime reconstruction of the source Hom coefficients is required.
This is **not** a proof that the exact vector is a Laurent-regular
solution, a rational equality with the modular pole kernel, or a
verification of the positive deck identification of the complete
degree-paired family.

## Ward propagation: hypotheses and conclusion

Let (N_+=L(y,k)) and (N_-=L(y,\ell)) for a transverse (y),
so (N_+) raises boost and (N_-) lowers it. At
(p_\delta=k-2\delta\ell) the identity
(J_y(\delta)=N_++2\delta N_-) fixes (p_\delta).
For the actual equivariant generic family (F_\delta),
$$
 F_\delta(N_+v)=J_y(\delta)_{\rm raw}F_\delta(v)
                  -2\delta F_\delta(N_-v).
$$
The raw polynomial cochain lattice is stable under the ambient
action on the right, with no Laurent coefficients in this (J).
It is important to use raw ambient cochains here, not an
arbitrary gauge-split projection at the special fibre.

The opposite nilradical kills the bottom boost, and the raising
nilradical with the compact Levi generates the irreducible finite
source by boost-ordered PBW. If the family is regular for every
bottom compact input, the displayed identity proves regularity
successively in every source boost, because the correction contains
only known lower input. This needs only the true generic stabilizer
equivariance and the raw lattice, not a Regge-type inference from
finitely many higher-boost scalar poles.

A faithful lowest-boost certificate uses all raw output arrays and
all compact input components in each fixed bidegree at the dense
gravitational evaluation point, or an exact polynomial identity.
The evaluation map for an equivariant cochain-valued **map** is
injective on that complete array by orbit density. Keeping a
single compact input fixes an extra variable: transitivity on the
Lambda orbit alone does not recover the other compact inputs.
The d1/d3 sampled sites are not these complete arrays. For the
pure J-positive invariant-order-zero family at boost −5 the
negative raw counts are odd d=1 and 3; a retained J-negative rail
with its extra half-root factor has separate even d=0 and 2
conditions. No modular rank statement, however large, can replace
an exact vanishing identity for the constructed characteristic-zero
family.

Finally use the [punctured atlas and actual gluing](../p05_full32_standalone_117_punctured_null_review-20261208.md)
to descend across the null orbit, with only invariant denominators
that are units at null and actual spin-root deck compatibility.
For the documented normal ambient localization and actual
[reflexive prolongation](../p05_117_matched_origin_extension_review_20261208.md),
a descended section regular on that punctured neighborhood extends
across the vertex as an actual selected section, by the direct-image
identification. This does not prove arbitrary global polynomiality
outside the localization or local freeness at the vertex. A
positive occurrence assertion still needs selected image membership
through this prolongation and a nonzero ordinary boundary-free value.

No physical probe was performed by these checks.
