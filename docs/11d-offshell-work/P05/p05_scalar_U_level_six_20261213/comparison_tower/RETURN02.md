# Two unrestricted top tests at height 14

Use [SEVEN-LEVI](SEVEN-LEVI.md) and [RIDGE](RIDGE.md) for a strict
free quotient, allowing arbitrary lower packages. All assertions here
concern the full vertex top W0, not a chosen subsystem of fields.

## Forms through degree two

There is no top consisting of scalars, vectors and two-forms
G0,G1,G2 in any multiplicities. Without G2 this is RIDGE.
To handle G2 without assuming any kernel splitting, use the
**composite** of the lowering charge X with its raising first
derivative H in the normalized square. Project the output onto
one fixed G2 copy by a multiplicity functional. For each source
copy of Gj the resulting two-label matrix, regarded as a map
S tensor Gj to S tensor G2, is equivariant. Its symmetric
label part is zero except on j=2, where it is the identity
times the chosen functional. This holds on the entire top by
polarization: the other order starts with H and is zero by height.

Put C = gamma contraction, E = its transpose using left wedge.
Use the maps

    E^(2-r) C^(j-r) / ((2-r)! (j-r)!),    0 <= r <= j <= 2.

In orthonormal coordinates the entry between subsets I,J of
sizes 2,j with overlap d is choose(d,r) gamma_I gamma_J^{-1}.
Indeed the factorials cancel all orders of removal and insertion.
For each kept r-subset R in the intersection, rephasing both
blades with R last cancels each exterior shuffle sign twice.
There are choose(d,r) such R. The triangular coefficient matrix
proves independence, hence completeness by the j+1 shared
multiplicity-one channels. The spin matrix is symmetric exactly
when (2+j-2d) mod 4 is 0 or 1.

Use the pulled-back coefficients f of length 11 and head 3111 or
3333 as in SEVEN-LEVI. For each j,r sum f over the input copies
weighted by the corresponding unknown composite coefficient.
Treat every such sum as an independent highest tensor. Impose:

1. For symmetric entries the binomial combination vanishes unless
   j=d=2, where it equals the desired projected head coefficient.
   Leave this last combination unrestricted.
2. For each twelve-mask impose zero on the raised-slot insertion
   after applying the maps above to the corresponding tensors.
   Indeed the tuple before H is already killed by X by the
   off-Levi equation, so this composite must vanish too. In
   particular the sum includes both lower species, not just G2.

[Direct audit](ten_return02.rs), [output](ten_return02.log):
the highest bases have 9 and 4 vectors over both input lists
of 958 and 90 columns respectively. The two target-2 systems
have 1224 and 117 rows, and ranks **22/22 and 9/9**. Thus even
the unrestricted diagonal combinations vanish. Injectivity of
the joint pullback excludes every G2 multiplicity. No iteration
or claim about a surviving lower rank is necessary.

The bases are exact integer lifts checked on all raises;
independent free coordinates and pivot counts give completeness.
The selected integral rows are eliminated again with arbitrary
precision. The code uses common scale 576 and checks the maps
also by descending from r=min(i,j) at target i via

    M_(r-1) = (EC - (i-r)(10-i-r)) M_r / ((i-r+1)(j-r+1)),

from [C,E]=9-2 degree. The [larger calculation](ten_upper_slots.log)
uses the opposite order and a different prime; at length 11,
support 7, the two heads both have zero dimensions. No other
exploratory support from that file is used.

## One higher symmetric species

Suppose instead W0 contains H1=4000 and otherwise only forms.
S tensor H1 is Z + 5111; no form feeds 5111. For any multiplicity
functional in the transpose image of the 5111 arrow, its two
head readings must satisfy the 5111 raised-slot condition alone.
A nonzero highest tensor in Alt11 S tensor H1 has nonzero
coefficient at the highest H1 weight: at minimum depth in H1
the raising equations toward smaller depth force all simple
raises on that factor to vanish. This coefficient has transverse
first coordinate 4 in H1, hence -1 on the eleven-mask and just
five of the eight bit-zero-positive labels occupied.

For any missing positive label r, insertion retains the separate
spinor index gamma_+ applied to the signed complement of r.
This bijects the eight positive masks with themselves. The pair
of that index and the enlarged wedge determines r and the original
mask, so no other term can cancel it. The output first coordinate
is 5, pure 5111. This contradicts the raised-slot condition.
Thus only Z remains on each H1 line. For the seven-derivative
label of [EIGHT-SUPPORT](EIGHT-SUPPORT.md), coordinate -1,
the extreme -4 must go to -5, absent from Z. But |-4-7|=11>7,
so that action must be injective. This excludes the stated H1
case independently of the dual projection.

