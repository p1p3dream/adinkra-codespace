# Five types: three supports and one forced orientation

Continue [FIVE-MIXED](FIVE-MIXED.md). The following are necessary
conditions on a nonzero free quotient C of N, not a construction.

## Completing the top and spare cuts

The [list check](ten_spare_hook.rs) binds all 12 prior lists and
their cone rays [here](ten_spare_hook.log). Three singlet cases were
already excluded. On both lists starting with 30, the top has only
S, Z, W and 3331. The G4 diagonal transfer is invertible on every
such copy. For 3331 the same [Casimir recursion](TOP-FOUR.md)
starts at grade 3 with c=30 and gives 63 to G4, then 504/5 from G4
to itself. Thus the surplus at G4 cannot be negative. But label 20
contributes -1 and the other height n-1 contributions are zero.

Three more lists start with 42 and contain 28. Here the first three
heights have the form

    W0=d trivial,   W1=(d+s) S + z Z,      z>0,
    W2 has s+z copies of G4 and z copies of each H_j.

Indeed 42 has tail 1 and descends two units to an eight-vector;
28 supplies Z-S, 27 supplies S, both with no one-unit descent. The
remaining labels supply neither G4 nor any H_j at height n-2.
Use [the spare construction](../compensator/DESCENT.md), but **not**
its assertion about the absence of Z in W1. Put L=X(S)W0,
R=Y^t(S)W0*, and use the two dual spaces Ann(R)/L and Ann(L)/R.
Each has (s-d)S+zZ. For the first images use X and the indexed
transpose of Y modulo images of L and R. Those latter images have
neither hooks nor G4, since the two letters alternate on W0.

On the hooks and G4 the same two inequalities (1) of TOP-FOUR hold
with this reduced input and with W2 capacity reduced by the mixed
swap, d copies of each G_j. Indeed both enlarged images annihilate
one another; the mixed map kills the forward image and factors
through the annihilator of the reverse image as in
[PARENT](../minimal_tower/edge641/PARENT.md). Its rank is the swap
on S tensor S per top copy, using surjectivity onto R* and injection
into L. For the derivative, correct representatives of kernel
elements by L and R so the contractions are literally zero (on
these types this is automatic). In the other ordering the derivative
terms vanish because all raising maps kill Ann(R) and all lowering
maps from W0 land in L. No assumption on the first derivative of
the span of two-letter images is made.

Consequently these types have zero surplus for the reduced test.
The shared hook argument in FIVE-MIXED gives a Z line on one side
missing every hook and G4. Use a pure Z section. The same unit
charge kills its weight 12 vector: neither the remaining outputs
nor the removed two-letter images have that weight. But at W1 any
cycle for a unit lowering charge comes from W0 by the differentiated
square, hence lies in L, with no Z. Likewise on the dual. This is
a contradiction even when the derivative of the two-letter span
could have a Z component.

## A short line is forced on one side

Four lists remain, with top t copies of G_j for j=2 (one list)
or 3 (three lists). Write V_l for the gamma-traceless l-form
spinor, l=0,1,2,3, so V_0=S and V_1=Z. By the minuscule rule
S tensor G_j contains V_0 through V_j once. Only S,Z have surplus.
Every consecutive gamma transfer is nonzero. Otherwise the initial
segment would be invariant under all gamma matrices, since vector
edges only join consecutive nodes or stay put. This forces a
subspace S tensor T' by the full Clifford action, impossible by
irreducibility of G_j. The last self-transfer is nonzero too:
the weighted mean from TOP-FOUR at V_j is
(5 c(V_j)+4(9+c(G_j)))/9, strictly above c(V_(j-1)) in both cases.

The zero-surplus kernel argument at V_j and down to V_2 therefore
gives complementary annihilators in the top multiplicity and its
dual. On each of those subspaces the first map has only S,Z
outputs. Call this a short line. We show it can only occur on the
original side, so **every** original top line is short.

## Three lowering letters vanish on a short line

Write gamma_I for an ordered blade in nine axes. A universal first
image in the two channels S+Z = vector times S has coordinates

    P_i(v,I) = [i in I] gamma_I v,       |I|=j,

on input the coordinate form I, after multiplying the i-th output
by gamma_i. This is exterior contraction followed by Clifford
multiplication before the coordinate change. The sum is j gamma_I v
and the centered array is nonzero, so it covers both
multiplicity-one channels. Allow arbitrary linear postcomposition.

A scalar functional on a two-letter image thus gives matrices
sum_{i in I} D_i gamma_I, skew for every I. Expand D_i on the
256 blades M of length at most four, with coefficients d_(i,M).
For fixed I multiplication by gamma_I permutes these lines up to
sign and volume duality. Therefore for each M separately impose

    sum_{i in I} d_(i,M)=0 when |I xor M| is 0 or 1 modulo 4.

[Exact ranks](ten_form_paths.log) by [grade](ten_form_paths.rs)
give dimensions per M for grades 0,1,2,3,4 of 9,1,1,0,1 (j=2)
and 9,1,1,0,0 (j=3); equal-grade masks are permutations. For a
third charge replace each independent coefficient by a linear
functional on S and require antisymmetry in the new and adjacent
slot. [Two Clifford frames](ten_form_cube.rs) give full column
ranks [2880/2880 and 864/864](ten_form_cube.log) modulo 65521.
The first elimination uses all symmetric-blade rows before the
second. Equivalently it parametrizes the pair equations over the
residue field; no residual kernel means that the joint integral
homogeneous system has full column rank in characteristic zero.
The two frames do not assume the actual dimensions of the images.

Raising labels already kill a top line, hence kill every descendant
by anticommutation. On the indexed dual a short line would thus
give a nonzero common charge-killed covector at height at least
m-2 >= 10 by taking a last nonzero descendant. This covector
factors through M/JM for the vertex M. But the only available
heads 1408 and 4224 have first coordinate at most three by
[TEN-GATE](TEN-GATE.md). This excludes every dual short line.
It is essential which side is the quotient.

## The two-form fails

For j=2 the full V_2 capacity goes to the transpose, so ker Y
in W1 contains only S,Z types. For a unit q any two-letter image
is a cycle for X(q) by the cube result, hence is hit from W1.
Its preimage must be in ker Y since Y X(q) = -X(q) Y and X(q)
injects on W0. Choose q in the two opposite all-equal weight
lines as in FIVE-MIXED. The torus with sum of four coordinates
zero fixes q. On it G4 has weight (2,2,-2,-2), absent from S,Z
even modulo the all-one line by the [144-weight check](ten_form_control.log).
Thus G4 cannot occur in the two-letter image.

For any single top line that image has dimension at most 180 by
the pair calculation. Its only possible types are those of S times
(S+Z), so H2,H3,H4 are too large. The other types except G4
have no size-four sign mask for the subgroup of even axis sign
changes: G0 through G3 use their own indices and H1 is symmetric
traceless. The pair coefficient M transforms on that subgroup by
its mask (conjugation on blades with the input I sign canceled).
Consequently the upper bound drops to 9+9+36=54 without G4.
But the first image on the line must contain Z by unit injection
Each nonzero top line needs a Z projection; by linearity the map
on multiplicities has rank t. The joint first image therefore has
at least 128t dimensions. On W1 the kernel of X(q) is X(q)W0,
of dimension 36t by the first jet. Thus at least 92t second
dimensions are necessary, against at most 54t by summing over a basis.

## Three-form orientation

For j=3 the spinor component is impossible. If present, choose an
output reading gamma_I v as above. Apply the alternating row
identity of [THREE-KERNELS](../compensator/THREE-KERNELS.md)
to X(v) on the top line. The skew part must produce
|v|² gamma_I u - (u,v) gamma_I v. Its terms have the form
D_(M,k) gamma_I v v^t gamma_M u for k in I, |M|=2 or 3,
absorbing any common sign into D. Polarize v v^t to a symmetric
blade A of grade 0,1,4. Multiply by gamma_I inverse on the left
and A on the right, take normalized trace, and commute blades.
Writing chi for their commutation sign gives

    sum_{M,k in I} chi(M,I) chi(M,A) d_(M,k) = 16 [A=1] - 1,

where M runs over all skew blades, k runs over I and d is the
normalized trace of D_(M,k) gamma_M. Average over permutations
fixing axis zero. The twelve columns are indexed by grade of M,
whether zero is in M, and whether k is zero, in M or neither.
[Elimination](ten_hook_fierz.rs) gives the [13-row relation](ten_hook_fierz.log);
[direct signed products](ten_form_control.rs) verify zero on all
columns and -120 on this RHS. Every individual omission or sign flip
breaks annihilation. This test does **not** forbid a pure Z: the
centered array has residual -40 - (-120)/3 = 0.

Thus all original three-form tops have only Z first images. They
inject on multiplicities. The same mixed bracket forces Y onto
S tensor W0: its image includes the gamma translates of all the
other summands, including V_1 by transfer from V_0 and the
remaining types by V_2,V_3 adjacency and the V_0 self-transfer
(nonzero by the S diagonal test in FIVE-MIXED).
In particular at least t extra Z copies are needed. With only Z
the pair bound is 8+36=44 per line (impose sum_i d_(i,M)=0).
Only H1 can occur: masks 0,2 permit only the scalar, G2 or H1
among types of size at most 44, and S times Z has no scalar.
At least 128t-84t=44t dimensions are required by the cycle argument.
Hence each basis line attains 44 dimensions, impossible from copies
of the 36 alone. The terminal image is t copies of H1, killed by
all vertex charges. This is a vertex subspace, not a wave count.

The three lists still open are (15,14,8,7,1), (45,44,28,27,8),
(45,44,28,27,18). These are necessary conditions only. No
conclusion is drawn about supports of six or more types.
