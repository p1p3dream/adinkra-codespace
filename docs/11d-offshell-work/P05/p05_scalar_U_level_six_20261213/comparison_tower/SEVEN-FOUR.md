# Four second-layer channels rule out all 24 scalar-vector prefixes

From [109](SEVEN-SHORT.md) to **85 undecided seven-package supports**.
This is still the [strict free deletion problem](FREE-DELETION.md) on
the ordinary incoming module at the momentum origin, in characteristic
zero. It concerns the discarded quotient C, not a field equation.

Use the doubled first-height slices W0,W1,W2 at m,m-1,m-2 of C/momentum,
with m=14 or 16. Write W0=d scalars + t vectors V of Spin(9), t>0,
S=16 and Z=3111. Use the four channels

    B = (G2,G3,H2,H3) = (2200,2220,4200,4220).

Write b(U) for the sum of these four multiplicities in U. We show
b(W2)>b(S tensor W1)-t but the package columns give equality.
All tensor products and transposes below use the indexed convention
of [TOP-FOUR](TOP-FOUR.md); the compact metric is for computing
intertwiners, not an action on C.

## 1. First images and the indexed dual

Let X lower, Y raise. Put L=X(S)W0 and R=Y(S)^t W0*. Both have
t copies of Z by the two-letter and fixed-label argument in
[SEVEN-HEAD](SEVEN-HEAD.md). In particular this is a rank assertion
on all vector copies, not just their basis vectors. Write L=l S+t Z.

The pure dual second image R2 has d+t each of G2,G3 and t each
of H2,H3. Here is the certificate. Same-side letters alternate, and

    Alt² S = G2 + G3,
    V x G2 = G1 + G3 + H2,   V x G3 = G2 + G4 + H3.

A deficient channel gives a relation on its whole irreducible
summand, for some nonzero tuple of multiplicity coefficients.
Choose the indicated scalar and vector copies as coordinates,
omitting a zero species. For G2,G3 they can mix. At length eleven
pull any output functional back to these selected tops. By exterior
duality on S its components are F_i in Alt^5 S (i a vector basis
label, or 9 for a scalar). The relation, multiplied by arbitrary
nine more letters, says the following sums in Alt^7 S vanish.

Let beta(I) be the skew Clifford blade for the exterior word I,
with one index raised by the spin metric. In the formulas absorb
nonzero constants per species into F. Use the basis e_i and its
metric dual e^i. Write pos starting at zero.

    G2: beta(I) wedge F_9 + sum_i beta(e^i wedge I) wedge F_i, |I|=2
    G3: beta(I) wedge F_9 + sum_(i in I) (-1)^pos(i) beta(I-i) wedge F_i, |I|=3
    Hj: beta(I) wedge F_i, |I|=j, i null in I, no mate in I.

These are the vector contraction adjoint and exterior coproduct,
respectively. The former is nonzero already on I=e0 wedge e1
with e^i proportional to e2; the latter has distinct vector entries.
The hook inputs e_i tensor I have zero trace and wedge, so are pure.
Only necessary rows are used.

In the spin basis indexed by four-bit masks, axes 0..3 create,
4..7 contract and 8 acts by parity. Thus the null-pair metric
entry is 1/2, e^i=2 e_(i xor 4) there, and e^8=e_8. The symmetric
spin metric pairs complements with sign (-1)^popcount(mask & 10);
each generator is self-adjoint. Bit present has doubled weight +1.
At torus weight xi use spin monomials of weight xi+wt(e_i) for F_i.
The first calculation antisymmetrizes blades without dividing by
factorials; the audit uses twice the ordered product minus the
signed paired contraction, i.e. twice the normalized blade. These
are nonzero uniform rescalings per component, not relative sign
changes within a coproduct.

    test           G2    G3    H2    H3
    columns        962   962   742   742
    rank           962   962   742   742

Totals are over 12 dominant blocks per channel, not dimensions of
the entire representations. [Exterior rows](ten_dual_fock.rs)
and [contraction](ten_dual_contraction.rs) use 65521. For each hook
the 852 columns include 110 for axis 8, identically absent from the
tested rows. All other columns are independent. By signed permutations
of the four torus axes every weight reduces to a dominant one preserving
this null subset. Thus any solution of the FULL hook system vanishes
on all eight null axes. The full solution space is Spin(9)-stable,
so it vanishes on their orbit span V. This does not assume a
zero-weight test in a spinorial module.

The independent audit uses anti-dominant blocks, eleven occupied
letters, removal of two with the sign of the intervening letters,
reverse pivots and prime 1009. Its [first log](ten_dual_audit.log)
has full H3 rank 742; the driver then stopped on a wrong expected
total 752. [Continuation](ten_dual_finish.log) covers the other
original blocks without repeating H3. [Dual-frame audit](ten_dual_coframe.log)
checks G2 separately. The [block reconciliation](ten_dual_reconcile.rs)
checks the counts of the original three channels against the
unrestricted scalar slot count. Nonzero modular minors prove the
needed injectivities in characteristic zero. No modular nullity
is used to infer an exact kernel.

Consequently length eleven vanishes on each selected top. The opposite
letters kill that top and can be moved to act first. A last nonzero
descendant is therefore killed by every letter at indexed height at
least m-10 >= 4, impossible: the indexed dual socle pairs with the
head, a quotient of Gamma_3 with absolute first height at most 3.
This proves all four ranks.

In particular R is the entire first input S x W0* injectively mapped.
Indeed a missed S would give a relation on a scalar and/or vector
combination s, (gamma_i s)_i. Multiply by a second letter and take
the G3 part on the spinor pair. The scalar term gives beta(I); the
vector term is the skew part of gamma_i gamma_I, |I|=3. It is zero
off I and is the signed two-blade on I, giving exactly the forbidden
G3 relation. The Z assertion above completes the argument.

## 2. What the forward vector copies cost

Fix a unit q. Normalize the same-sign derivative H so
H(q)X(q)+X(q)H(q)=1. This holds on the free quotient itself.
For v in a vector top, w perpendicular to q, use

    H(q) X(q) X(w) v = X(w) v - X(q) H(q) X(w) v.

Project onto the first Z of a marked nonzero vector multiplicity
line. Choose the Z projection left-inverse to the full vector
multiplicity injection followed by a functional taking that line
to 1. Thus other vector copies are accounted for, and scalar parts
cannot contribute. Identify Z with the gamma-traceless part of
V x S. The last term, modulo gamma trace, is a scalar multiple of
the G1 column below: S x S meets V x V only in G0 and G2, and
the scalar part is zero for w perpendicular to q.

For each possible two-letter type the return to Z is unique up to
scale (S x Z contains each once). For clarity, compute inputs
e_v tensor sum_I <gamma_I q,w> I with |I|=k=2,3. Use contraction
followed by its transpose for G_(k-1), and wedge followed by its
transpose for G_(k+1). Divide those operators by 10-k and k+1
respectively to make projectors; 168 times their complementary
projector is the Hk column. For the G columns use the undivided
operators. Return e_j tensor I to e_j tensor gamma_I q, projecting
off gamma trace. In particular on G1 this gives the contraction
sum of the skew two-blade coefficients against v, tensored with q.
All six columns below are nonzero, so this exhausts the freedom.

[First test](ten_vector_return.rs) differences the nine Clifford
coordinates to remove the trace. [Independent test](ten_return_minors.rs)
uses 9I minus trace-adjoint times trace. With q the first coordinate
in [this real frame](../minimal_tower/edge641/nucleus.inc), the four
rows (v,w,output axis,output spin bit-index), zero based, are

    (0,1,1,0), (0,8,8,0), (0,1,4,2), (8,9,0,1).
    G1  G2  G3  G4   H2    H3   RHS
    -8  -7  -9 -12    0     0   -1
    -8   0   0 -28    0     0   -1
    -1  -2   0   3  693   594    1
    -1   0   0   1  189  1134    1

For columns (G1,extra,G4,RHS) in B order the determinants are
162,-162,72576,-77760. Therefore even allowing BOTH G1 and G4,
every nonzero vector line uses at least two of B. Every triple
of the four forward multiplicity maps must be jointly injective.
Summing those four triple bounds gives b(L2)>=4t/3 for the pure
forward second image. This does not assume additivity of line
images or of scalar and vector images.

## 3. Capacity after the mixed term and spares

The mixed ordered product is onto S x L. Indeed collect all raising
maps W1 -> S* x W0, onto by fullness of R, exchange the two labels,
then use the surjection onto L. Anticommutation changes only the sign.
This product factors through Ann(enlarged R2)/enlarged L2 in W2:
take the enlarged images from Ann(L) and Ann(R) respectively.
The raising after lowering kills Ann(R), and all such products
land in L. Thus the mixed rank adds to BOTH enlarged dimensions.

The spare spaces Ann(R)/L and Ann(L)/R pair perfectly. By
[the corrected-lift argument](../compensator/DESCENT.md), kernels
of the reduced maps modulo L2,R2 annihilate through the transverse
gamma blocks. Indeed subtract L and R tensors making the reduced
kernel contractions literally zero. This does not change the spare
pairing. In the other differentiated ordering the input is killed
by raising and the output kills L.

On B the feeders and an invertible matching for each are

    1111: G2-G3              5111: H2-H3
    3111,3311: G2-G3 and H2-H3
    3331: G3-H3.

Use [nonzero adjacent blocks](ADJACENT-BLOCKS.md) in both directions.
For each ordered edge one can contract to a scalar matrix on
multiplicities, block diagonal by feeder. A generic linear combination
on the direct sum is invertible: for each feeder separately the
displayed matching gives a nonzero determinant polynomial, so their
product is nonzero. This avoids double counting a shared vertex.
The two reduced gains together therefore cost at least b(S x spare).
Since b(S x R)=2d+6t, while b(R2)=2d+4t, adding everything gives

    b(W2) >= b(S x W1) - 2t + 4t/3.

## 4. Actual support ledger

[Initial scan](ten_four_price.log) uses only the first two matching
pairs, giving 23. [Final check](ten_four_check.log) includes the
3331 matching, giving 24, not 23+24. At height m-2 add V x W0 to
the highest rows by the single off-Levi root descent (top first
coordinate strictly above the tail); this adds exactly t to G2
among B. The [column check](ten_four_check.rs) verifies the whole
top, every feeder, and b(W2)-b(S x W1) for every package, without
ray assumptions. For both prefixes starting 43,42 and 105,104 the
difference is -1 on the first column and zero elsewhere. Thus the
deficit is t>0. This includes the two 82 lists and the 30,29 list.

Use only the 85 pending lines from ten_four_check.log going forward.
The preliminary nine cuts are included, not added. No exploratory
margin or partial all-pairs output is used. No conclusion on other
supports, general irreducibility modulo gauge, or an action follows.

### Stronger form using the full return, not just its line supports

Take ONE left inverse from the first Z multiplicities onto the
t marked copies. Use it on every row. Now the four literal rows
are vector equations with t-by-t matrix coefficients: RHS times
identity, and each channel column times its forward-return composite
A_i. Each A_i factors through the forward rank of that channel.
The skew correction has exactly G1 shape since the contraction
e_v into sum_ij <gamma_ij q,w> e_ij is the infinitesimal skew action
on e_v up to one sign. Its matrix is absorbed in the G1 coefficient.
Pass to the quotient of the four rows by the G1 and G4 columns.
The determinants show the quotient has dimension two, and every
remaining column is independent of the RHS. Use a nonzero functional
annihilating that RHS there, and another with value one on it. Then

    sum a_i A_i = 0   (all four a_i nonzero),    sum b_i A_i = I.

The stack into the direct sum of the four images is injective. Weighted
addition with coefficients a_i from that sum is onto, since the images
span the target. The stack lands in its kernel. Thus the forward cost
is at least 2t and b(W2)>=b(S x W1). This uses the matrix relations:
the line-support assertion by itself gives only the 4t/3 bound used
above. For this refinement and the weaker inequality the 3331 match
is within B only, not a claim that 3331 cannot feed G4 or H4.
