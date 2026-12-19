# A second-order obstruction to freeness of the joint image

**Decision.** Over the characteristic-zero momentum germ of
[MIXED](MIXED.md), the image of (G,D) is not free at zero. Here G is
the Cartan quartic differential and D the second 4224 anchor, not
the incoming differential. The [character](GD-EXACT.md) and
[wave](GD-WAVE.md) tests both pass. The failure is strictly local
at the origin in the sense that it is detected there; the proof
does not compute the entire nonfree locus.

With the assumptions of [G-LOW](G-LOW.md) and
[SCALAR-BRIDGE](SCALAR-BRIDGE.md) this closes every homogeneous
weight-two list containing a detector of G. It also closes the
last case in the [two-type classification](ENDPOINTS.md). This is
not an assertion about arbitrary operator lists, nonfree quotients,
or full 11D off-shell irreducibility modulo gauge.

## From one quadratic solution to independent constant terms

Use the ordinary cubic cover A = Gamma3 tensor exterior theta over T,
Gamma3 = B3 + I3 = 4224 + 1408. Write L for the kernel on A and C
for the actual image, unchanged by quotienting out incoming gauges.
If C is free, L is a direct summand of A. Therefore

    L intersect m^r A = m^r L,    m = (momentum).

In particular, each tensor coefficient of the first nonzero term
of any solution must itself lift as a constant value of a solution.
One can also apply a retraction onto L and compare lowest orders.
No charge-compatible retraction is assumed. A linear lift of a
whole irreducible space of constants gives equivariant finite jets
by averaging over compact Spin(11). Keep theta degree minus twice
momentum degree fixed, since G and D are homogeneous separately.

Write H_k for traceless symmetric tensors and (k,l) for a two-row
tensor in **undoubled** orthogonal coordinates. D_j is the term of
D of momentum degree j; D_2(s,t) uses symmetric polarization, so
the diagonal is D_2(p,p). Every numeric D row below uses a common
factor 10. We work over the complexification.

Use the [tail](GD-TAIL.md) with the common factor (p squared)^4
removed. The six H2 columns at theta 25 and three H3 columns at
theta 27 have the following joint solution:

    X = (-76,-1,0,-1,0,-14),   a = (-48,-4,4).

The coordinates are primitive integral lifts in file order, not
residues. X is nonzero. Its polynomial X(p,p), with X traceless,
satisfies D_0 X = 0. The top harmonics of orders three and four
are solved by a and zero, respectively. In equations at the
highest null vector u, writing X also for X(u,u) and a for a(u,u,u),

    D_0 a + D_1(u) X = 0,     D_1(u) a + D_2(u,u) X = 0.

The lower H1 error at order three is soluble by the 2 by 3 block of
rank 2. It cannot affect H4. At order four H0,H2 are soluble by
ranks 1,2. All corrections are in I3. At orders five and six the D
targets are B3 at theta 29 and 31 and contain no required symmetric
harmonic, by the [exterior character fold](gd_hook_shapes.log);
at 31 even the first coordinate is at most 2. There are no later
terms. **G vanishes identically** on this entire polynomial: I3
maps to zero in the Cartan algebra at every momentum.
This constructs an actual solution starting at order two, not
a solution just to a highest-ray subsystem. Because X is nonzero
on H2 and trace-free squares span H2, freeness forces lifts
of X(A) for arbitrary A in H2, with momentum now independent of A.

## Two necessary jets

Write Y(A,p) and Z(A,p,p) for the first two corrections, of theta
degrees 27,29. They may be taken in I3: the B3 part at first order
is closed under the zero Cartan differential. It is an incoming
Cartan boundary by the Koszul resolution length 16. Subtract the
full ordinary incoming differential on a lifted preimage starting
at order one. This also changes Z, which is allowed. Both rows
annihilate the whole gauge. Repeat at second order. In particular
this uses the full space of possibilities modulo gauge, not just
the deformations of the symmetric polynomial.

Take u and w independent orthogonal null vectors, tags 10 and 8.
The long-root lowering P for the first simple root takes u to w
and w to zero. The input action here is dual to the polynomial
coordinate action. The [audit](gd_hook_audit.log) checks these signs
directly on the two gamma matrices. Products in symmetric powers
are averaged. Set

    h = 2(Y(u²,w) - Y(uw,u)).

This is the highest (2,1) evaluation. Applying P to D_1(u)X gives
D_1(w)X + D_1(u)P X. Hence the necessary equation is

    D_0 h + 3 D_1(w) X - P D_1(u) X = 0.

The [11 by 12 matrix with error appended](gd_hook_jet.log) has
exact ranks 10/10. The whole solution is the vector

    (0,0,-6384,6864,-11448,236,360,-552,-512,32,-8,-36)

plus arbitrary multiples of the first two coordinate vectors.
No other first-order choice contributes to the following test.

Apply the order-two equation to the highest (2,2) tensor

    W = u² tensor w² - 2 uw tensor uw + w² tensor u².

The raising operator taking w to u kills W, and all traces vanish.
Put z=Z(W). In the first derivative terms the coefficients of
D_1(w),D_1(u) are respectively h/2 and -P h/2, by expanding W.
Thus even the unspecified first jets in the other types disappear.
Twice the required equation is

    2 D_0 z + 2 D_2(w,w) X - 2 D_2(u,w) P X + D_2(u,u) P² X
            + D_1(w) h - D_1(u) P h = 0.                     (1)

Equivalently, put R_st=D_2(s,t)X. The error before doubling is

    3 R_ww - 3 P R_uw + P² R_uu/2 + D_1(w)h - P D_1(u)h/2.

This follows by moving P past each derivative, not by acting on
the exterior factor alone on an arbitrary input.

## A three-coordinate certificate

At the extreme coefficient of the output B3, use the functional

    -9 [520093679] - 2 [788529119] - 6 [1039134719],

where brackets extract ascending exterior masks. It kills all
four (2,2) columns of D_0 on I3 at 29 and both free h variations
in (1) **over the integers**. On the five displayed error terms of
(1), in order, [forward evaluation](gd_hook_forward.log) gives

    926208 + 1137216 + 1348224 - 5221632 - 5489088 = -7299072.

Thus (1) is impossible. The [transposed calculation](gd_hook_lift.log)
moves the lowerings to the output and uses six times the undoubled
equation. Its last five rows alone have ranks **4/5** and give
-21897216 on the error [contrast](gd_hook_contrast.log). The other
four rows of the joint 6/7 calculation are unnecessary. No modular
rank deficit or conjectural rational reconstruction is used.

## Why the coordinates suffice

For a highest vector in R tensor exterior theta, evaluate the R
coefficient against the lowest dual vector. This is injective:
evaluation against its successive raises is obtained by raising
the exterior result, and these dual vectors span. In doubled
coordinates the extreme value has weight highest input minus
highest R. Its raising strings obey the defining relations of the
lowest dual. Conversely, these relations suffice: sending the lowest
dual vector to that value defines a map intertwining positive simple
generators by the lowest-weight presentation, hence a highest vector
of the stated total weight. For I3 the five raising exponents are
1,2,1,1,2. The [audit](gd_hook_audit.rs) checks the strings and
independence on the actual integer source columns. The extra lowering
relations hold because the lowest dual is killed by the lowerings.

[Character counts](gd_hook_count.log) and [two-row counts](gd_hook_shapes.log)
are obtained by multiplying the exterior character (complementary
degree when convenient) by the shifted coefficient highest weight,
discarding singular terms and folding to the dominant chamber with
Weyl sign. They give 12 and 4 input copies, 11 and 5 target copies
for the two jets. Thus the nullity two and the four second-order
columns cover every possible correction. The audit also checks
that the lower-harmonic columns in the polynomial construction are
genuine, and the target probe counts and ranks. For a target, the
extremal equations are necessary; the independent mask frames
suffice by the multiplicity count and the same string construction.

Both evaluators bind all 182 ordered pairs to the original row and
use the same exterior and gamma conventions. The second evaluator
does not transpose the derivatives. For an extreme input v of
first Dynkin label n and a dual functional t it uses

    (E_i t)(P^j v) = E_i(t(P^j v)) - [i=0] j(n-j+1) t(P^(j-1) v).

This computes true lowered inputs before applying the two letters.
It verifies the three highest polynomial identities and the first
hook equation on the full exterior coefficient. The integer audit
rejects a sign change and shows that dropping one supported row
destroys the contrast. A cross-term omission or a first-derivative
sign change also changes the forward read.

Inputs are in gd_hook_inputs. Build the readers with Rust 2021,
optimization and overflow checks. gd_tail_exact takes the gdtail
subdirectory; gd_hook_jet, gd_hook_lift and gd_hook_forward take the
parent directory. gd_hook_audit and gd_hook_contrast use the saved
rows in this directory. For verification without recomputation see
gd-hook.sha256. Neither this obstruction nor the wave test changes
the ordinary 583 origin comparison, the 329273 matched-image defect,
the 256 nonzero-null states or the +2 component versus -4 raw convention.

[Independent weight check](gd_hook_weights.log) uses the 3840 signed
Weyl images of the shifted **coefficient** weight, extracting the
complementary exterior weight. It verifies the extremal raising
strings on all required source and target frames and the absent
higher targets. [GD-FLIP](GD-FLIP.md) extends the proof to a
one-flip family even without a G detector.
