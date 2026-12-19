# No free mixed deletion by a moving quartic coefficient map

**Theorem.** In the linear pure-spinor pair of [MIXED](MIXED.md),
with its resolution and ordinary comparison premises, let

    F(p) = (P(p) tensor identity on theta) D_3(p)

on the free cubic cover. P is a regular linear map on the quartic
coefficients to a finite free coefficient target, nonzero generically,
with covariant generic kernel. Polynomial and formal germs at zero
are allowed. Then im F is **not free** over the momentum germ.
This includes all seven nonempty constant choices of [SLOTS4](SLOTS4.md)
and arbitrary orders of vanishing of P at zero. It is a theorem
about this family of reductions, not all strict supersymmetric
quotients, self-pairings or actions.

## Ray convention

Work in characteristic zero after complexification. Take the actual
kernel in the cover, not the kernel of a specialized matrix. If the
image is free, that kernel is a summand. On every non-null formal
ray it pulls back to the entire integral kernel by the complement
argument of [TOP17160](TOP17160.md). Indeed the generic rank there
is the generic rank over the germ by the initial-minor and orbit
argument in [CARTAN-MOVING](CARTAN-MOVING.md). In particular every
integral ray solution reduces to a vector lifting over the full base.

For a unit vector e the coefficient kernel over k((t)) at t e
has a particularly simple form. The three B5 slots restrict to the
D5 stabilizer with the following highest weights (ordinary units):

    1144 : (2,j,0,0,0)       j=0,1,2
   17160 : (2,i,1,1,j)       i=1,2; j=-1,0,1
   28314 : (2,2,2,2,j)       j=-2,-1,0,1,2.

This is orthogonal interlacing. All fourteen types are distinct
and have multiplicity one [dimensions](moving.log). Thus the
kernel is the extension of a fixed direct sum of these summands.
Even if P starts at positive order, **saturating the kernel and
then reducing** gives that same direct sum; taking ker P(0) instead
would be wrong. Say a slot is touched if at least one of its
summands is detected. This convention needs no choice of basis
or normalization on the output of P.

For a solution over the whole base, d_3 on its constant term must
vanish in each touched slot. In fact each individual theta coefficient
belongs to the intersection over rotated rays of the coefficient
kernels. This intersection is a B5-submodule and misses every
touched irreducible slot. This is where the identity on theta is
essential. The same argument applies to each Taylor coefficient
on a **fixed** ray with its fixed D5 detectors, not to arbitrary
coefficients with all detectors at once.

## 1. Both 28314 and 17160 are touched

Put M=ker(N -> im F) after the incoming gauge map. If the image
were free the sequence would split as momentum modules. M0 therefore
embeds into N0. Every element of M0 lifts from the kernel on the free
cover. The preceding argument places d_3 M0 in the 1144 tensor theta,
closed under d_4. The kernel of this d_3 on M0 is contained in the
ordinary 583, of types symmetric square, third exterior power and
vector times spinor.

**Plane bound.** Use the planes and evaluations of [PLANE](PLANE.md),
now at zero momentum. Boost both vectors of the isotropic plane L
with weight one. The spin space S_L has weight +1 and dimension
eight; it is the entire +1 space. As there, evaluating the quartic
on S_L and cancelling the nonzero bivector square shows that the
value on the plane is killed by contraction by all S_L. Thus it
lies in the exterior algebra of the annihilator, whose letters have
weight 0 or +1: the negative letters pair with S_L. For an input of
boost h, evaluation on the square of the plane bivector has boost
h+4 by equivariance. It kills all inputs below -4. Its kernel is
stable under the parabolic of L since changing the basis of L
scales the bivector. On a B5 constituent with highest weight lambda
the lowest boost is -(lambda_1+lambda_2). If below -4, the positive
Borel would generate the whole constituent from a killed vector,
contradicting joint injectivity of the plane evaluations. Thus

    lambda_1 + lambda_2 <= 4 on M0,

including its kernel, since the ordinary radical obeys this too.

**The module whose character matters is M0.** Restrict to Spin(10)
at a non-null e. By the incoming complex and [OPPOSITE](OPPOSITE.md),
the positive momentum Tor of N is 98,11,1, with the 98 equal to
55+11+32. The same holds for M by the free quotient. The character
of M0 under this stabilizer is therefore

    Fock tensor X  +  Res(55 + 32 + 1).

Indeed the alternating sum of fibres of an equivariant free resolution
is the character at generic t e, by restricting its free terms to
the ray and inverting t (the modules are locally free off zero).
Equivalently subtract the free image character from the corresponding
identity for N. The generic M is a module over the nondegenerate
32-charge Clifford algebra, giving the displayed Fock factor.
It is nonzero: N has nonzero positive Tor and is torsion-free,
so M cannot be zero or pure torsion.

For the two-plane boost the Fock maximum is 4: eight generators
have weight +1 and eight weight -1. Thus X must be trivial since
every nontrivial D5 highest weight has positive first-two sum.
Now for the **single** boost, Fock has a weight-4 vacuum, but
its weight-3 slice is exterior square of 8s + 8c under Spin(8),
with no singlet (each half-spin has symmetric form, and they are
inequivalent). The small Tor correction reaches neither 3 nor 4.
The weight 4 forces a B5 constituent with first coordinate 4,
necessarily (4,0,0,0,0) by the two-plane bound. Its D5 restriction
contains (3,0,0,0,0) by interlacing, requiring a Spin(8) singlet
at weight 3. Contradiction. The [Weyl check](moving.rs) distinguishes
the eight torus zero weights there from an actual singlet.

## 2. 17160 touched but 28314 untouched

Use the grade-18 sector of [TOP17160](TOP17160.md). On the residual
three-space take a non-null ray and use the two null labels of
the binary form. The 17160 top consists of three rows j=0,1,2
with common six-vector index i. Under the stabilizer of this
momentum the binary torus separates the three weights. On this
top the only D5 types present are (2,2,1,1,j-1), up to reversing
the order: the other types have first-four sum only five.
Each top is one six-space. Thus the coefficient test keeps a
subset of the three rows, with no mixing across them. The 1144
cannot contribute.

If all three rows are kept, the two-ray contradiction of TOP17160
applies verbatim. Otherwise make a ray solution with d_3 nonzero
in a missing row. Write a_i,b_i for the two Clifford labels and
f_0,...,f_3 for symmetric tensor entries. The equations are
a_i f_j + b_i f_(j+1). For missing row 0 take only f_0 nonzero,
a single first-label theta; for missing row 2 take only f_3,
a second-label theta. For missing row 1 take only f_1 nonzero,
annihilated by all b_i but with some a_i derivative nonzero at
zero. For off-diagonal binary form one use

    f_1 = theta_(1,0) product_i (1 - t theta_(i,0) theta_(i,1)).

Left contraction by the second label on the product equals wedge
by t times the first. In all cases restore the common filled
positive factor. The missing-row derivative contradicts the
vertex intersection condition. Even retaining no top row does
not evade this argument if the slot is touched lower down.

## 3. 1144 touched, 17160 untouched

Only the 1408 cubic feeds 1144 and it cannot feed 28314. Use this
source alone for the ray witnesses of [LAST1144](LAST1144.md).
The coefficient of doubled total grade 8 in 1144 is entirely in
the 770 for the parity-axis stabilizer; 54 and 320 have smaller
maxima. If 770 is missing, take x z_01 eta_01 H. Its parity-axis
wedge vanishes, and the constant contraction is proportional to
z_01² H, nonzero in this missing piece. That again contradicts
vertex intersection.

If 770 is kept, use the six-term k. It solves the parity ray and
must lift over the base. To recover the necessary derivative even
for a partial detector, let v be the null annihilator of mode 0
and take directions w=v+s e with e the parity axis and s nonzero.
These are non-null. The five negative vector directions form a
totally isotropic space perpendicular to w, including v. Products
of their bivectors projected to Weyl type are trace-free already
and lie in the transverse 770 dual for every such w. They test
the whole grade-8 component: the negative grade -8 subspace is
the full dual, with only the same alternation relations.

Consequently the coefficient of t in D_3 of the lift along t w
vanishes against all these tests, for every s nonzero. This is
polynomial in s before applying P; take the constant term in s.
Precisely the grade-8 part of the derivative equation in LAST1144
is forced, including its theta degree 19. Its functional reads
2 on the new term and zero on all corrections. Contradiction.

## 4. Only 28314 touched

This is exactly [the moving Cartan proof](CARTAN-MOVING.md):
restriction on cubics is onto and the target ignores the other
quartics. A proper generic rank loss would cost a full Clifford
factor while zero-momentum Cartan H^4 cannot reach its first
boost. With no rank loss the kernel is unchanged, so ORBIT-CUT
applies.

These cases cover all nonempty generic supports. No conclusion is
drawn for maps contracting theta or adding a different gauge complex.
The matched defect 329273, ordinary origin cohomology 583 and 256
nonzero-null wave states refer to different objects. There is no
change to the ordinary +2 versus raw -4 normal convention.
