# The unchanged four-form descendant has no nonnull physical image

19 November 2026. This applies to the pinned flat full-superfield identity and ordinary closed spacetime curvatures. It is independent of the earlier finite searches for local extraction maps.

## Hypotheses

Let \(G_4\) obey \(p\wedge G_4=0\) and let the Rarita curvature be the ordinary curl \(p\wedge\psi\). Require the unchanged identity
\[
 C^{-1}D G_4=-\tfrac14 W^2(p\wedge\psi)
\]
as a full differential identity, with \(W\) Clifford wedge. No source auxiliary term is allowed on its right. The derivative algebra is the pinned ordered PBW algebra, not an on-shell replacement for that algebra.

At \(p=e^0\), quotient exterior forms by \(p\) and use transverse representatives \(A\) and \(v\). The three-form \(A\) has 120 coordinates and \(v\) is a 320-coordinate vector-spinor. Absorb the common factor into \(v\), write \(M=W_{\perp}^2/2\), and let \(\nabla=C^{-1}D\). The identity becomes
\[
 \nabla_a A_I=M_{Ia}v,\qquad
 \{\nabla_a,\nabla_b\}=iB_{ab}.
\]
The coefficients of \(M\) come from the actual Clifford wedge, and \(B\) comes independently from ordered products of two transported derivatives.

## Two exact prolongations

Write \(x_b=\nabla_b v\). Differentiation and symmetrization give
\[
 M_{Ia}x_b+M_{Ib}x_a=iB_{ab}A_I.
\]
The entire 63,360-row system reduces to 32 disjoint sectors using the bit permutations of the signed gamma matrices. The verified solution is \(x=iL A+Nu\): all 120 three-form values pass this first test, and the kernel in \(x\) has dimension 130. This is why a single differentiation does not give the obstruction. The rational lifts and kernel basis are checked against every original row; normalized free coordinates and nonzero modular minors prove completeness over characteristic zero.

Next apply the derivative anticommutator to \(v\) using that solution. With \(y_a=\nabla_a u/i\), the literal equations are
\[
 N_b y_a+N_a y_b+
 L_b(M_a v)+L_a(M_b v)-B_{ab}v=0.
\]
The 168,960 rows are again partitioned completely into 32 sectors. Each sector has 130 auxiliary derivative coordinates plus ten gravitino value coordinates. All 32 exact 140-column blocks have a nonzero verified minor. Thus \(v=0\). Then \(\nabla A=0\), and any nonzero coefficient of \(B\) gives \(A=0\) by the anticommutator.

## Consequence for physical F

Rescaling the nonzero time momentum rescales the translation equations without changing this conclusion. Lorentz transport gives the same vanishing at all real timelike momenta; complexified Lorentz transport gives it at nonnull complex momenta. In particular, on an unconstrained source with polynomial momentum coefficients in the ordered PBW basis, the four-form and Rarita curl must vanish identically. The timelike open set already suffices for polynomial uniqueness. This conclusion does not depend on choosing a particular Lorentz-equivariant extraction formula from the source.

Consequently the frozen full-superfield relation cannot be retained unchanged in an off-shell local map with nonzero physical four-form and Rarita curvature. A candidate must change that equation, for example by supplying compatible auxiliary descendant terms, or impose field equations on the source and cease to be an off-shell construction. This does not exclude local off-shell constructions with a different relation, nor does it establish supersymmetry irreducibility. It does not close the fixed-family 77-column calculation.

## Null check against the actual equation complex

At \(p=e^0+e^1\), take the same gauge representatives with no \(e^0\) and substitute \(e^0=-e^1\) in Clifford wedge modulo \(p\). The transported translation form now has rank 16. The first prolongation still allows all 120 three-form values. The second leaves a 128-dimensional projected gravitino space. Differentiating those exact gravitino value constraints and substituting the first-prolongation lift cuts the three-form values to dimension 84.

These are not just matching counts. Every basis vector of the two projected spaces was substituted into the independent target Euler matrices. Both vanish, and the Euler ranks on the same gauge representatives are 192 and 36, respectively. The dimensions and inclusions agree, so the **projected finite-prolongation spaces** equal the physical Euler kernels on these null representatives. This does not construct full solutions for arbitrary initial data or verify survivors from the 77-column calculation.

### Exact full reduced solution at the reference null momentum

The finite-prolongation result has now been promoted to an explicit solution in the Clifford algebra obtained by setting the sixteen radical derivatives to zero. The sixteen active raw derivatives act on the 256-state exterior Fock space on eight generators. After extracting the common phase from the raw derivative and the gravitino, the operators are creation plus contraction and (i) times creation minus contraction. The bracket, including signs and the active derivative labels, is checked against both original fixtures.

On this minimal module, the literal four-form descendant determines the three-form from one invertible derivative and the gravitino. Matching the two operations that flip the same Fock bit leaves respectively zero, one, or eight parameters on 120, 128, or eight fibres. The remaining linear equations have a one-dimensional modular solution space at both Gaussian specializations of prime 65537. A normalized solution reconstructed over the Gaussian rationals satisfies all **983,040** original descendant coefficients exactly. The modular rank upper bound and the exact nonzero solution give an exact one-dimensional space of such realizations in this minimal module, with the stated Euler constraints.

An independent replay reads that solution, reconstructs the symmetric traceless transverse metric, and verifies the actual metric and three-form derivative blocks along with the reverse gravitino block. The reverse block agrees with the fixed physical light-cone convention after the field normalization `h_can=2h, A_can=-A` and the stated factor one-half on that block. All **34,816** active Clifford anticommutator cells pass, as do the Maxwell and Rarita Euler operators on each Fock basis state and the metric trace and transversality checks. The evaluation map has exact ranks (44,84,128) in the three physical sectors and joint bosonic rank 128. Thus the Fock space gives an explicit **(44+84\mid128)** physical solution, not just polarizations passing a finite truncation. It is a solution on the reduced null algebra at the reference momentum, not a nonzero polynomial off-shell map, not a result with arbitrary radical action, and not a survivor of the frozen source calculation.

The seed is in `reduced-null-minimal-module.json`; `reduced-null-physical-module-verification.json` is the independent replay. Both are in the artifact directory below.

The [radical replay](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/reduced-null-physical-module-verification-v2.json) adds a necessity check. All sixteen radical right-hand sides annihilate the Euler gravitino space, and the stacked active right-hand sides have rank 128 on that space. In the ordinary full null derivative algebra the descendant therefore gives (D_r A=0) for a radical derivative (D_r). Applying (D_r) to the active equations then gives (M_a D_r v=0), since every active derivative anticommutes with (D_r). The Euler condition is preserved by (D_r), so active injectivity gives (D_r v=0). The standard metric derivative relation and the invertible active derivative (D_0) then give (D_r h=0). These assertions concern the physical target modulo the ordinary gauge. They do not rule out radical-dependent *source* functions with the same target output.

## The mass-shell support has no higher thickness near the nonzero cone

Work on the local momentum slice \(p=e^0+t e^1\), with uniformizer \(s=t-1\). The target quotient replaces \(e^0\) by \(-t e^1\), so the projected Clifford wedge is affine in \(t\): a nonzero exterior term contains \(e^0\) at most once. The PBW translation anticommutator is also affine by construction. The first prolongation rank is the same at the null point and on the timelike open interval. Its null pivot is therefore a unit pivot for the local system, and its remaining rows follow from that pivot over the local ring. The exact normal form \(x=iL(t)A+N(t)u\) is obtained without dividing by \(s\).

The [transverse Smith replay](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/null-thickness-smith-v2-20261119.json) also agrees with a third Clifford and PBW anchor emitted directly at \(t=2\). It differentiates the first pivot solve and verifies its base and transverse coefficients on all 63,360 rows. It then reassembles all 168,960 second-prolongation rows, including the derivatives of both \(L\) and \(N\). In each of sixteen blocks with eight null gravitino directions, elimination of the unit pivot leaves a residual matrix divisible by \(s\). The residue of the divided matrix has a nonzero eight-by-eight minor. All sixteen minors are computed directly over a good prime, which certifies that the corresponding rational leading coefficients are nonzero. The other sixteen blocks are already nonsingular in their value columns at \(s=0\).

Thus the local second-prolongation system has 4,352 unit factors and 128 factors associated to \(s\), with no higher powers. Every auxiliary prolongation column is already in the unit pivot block. Since the remaining equations are \(s\) times an injective unit-pivot matrix, they force \(s v=0\) in any module over the local coefficient ring. Applying the first descendant and the nonzero active anticommutator then gives \(s A=0\). The result is stronger than generic nonnull vanishing, which would permit a higher power of \(s\). Here \(p^2=(t+1)s\) differs from \(s\) by a unit.

The smooth-cone version follows on a local Lorentz chart: normalize (p_0) by an invertible scale and rotate the spatial vector to the first spatial axis. The spatial norm is a unit near the reference null direction, so the normalization and rotation can be made over an etale neighborhood by choosing the unit square roots. They preserve the descendant and its derivative algebra up to invertible changes of basis. Lorentz transport covers the nonzero null cone. This does not assert a statement at the origin.

Once the outputs are annihilated by \(p^2\), the exact reference-null row identities give the Maxwell and Rarita Euler conditions, modulo the ordinary potential gauges. Thus the unchanged descendant already enforces those on-shell equations near the smooth cone; it is not merely a relation compatible with imposing them later. The metric multiplet, the origin, and alternative auxiliary descendants are not constrained by this Smith calculation.

## An auxiliary correction cannot be chosen from timelike capacity alone

The known Bianchi-compatible correction uses the two primitive terms \(p\wedge(U_3+W U_2)\). On a perpendicular ten-dimensional slice at timelike momentum, primitive \(U_3\) already covers the entire 3,520-dimensional closed quotient by itself. Indeed write \(U_3=u+e^0\wedge b\). Its full trace vanishes exactly if \(b=-(\Gamma^0)^{-1}T_\perp u\) and \(T_\perp^2 u=0\). On the complementary physical image, the exact identity
\[
 T_\perp^2 W_\perp^2=112I+32 W_\perp T_\perp
\]
has eigenvalues 112 and 432, so that image complements the kernel. All 320 basis columns of this identity were checked.

This simplification loses quotient directions on the null cone. At \(p=e^0+e^1\), the kernel of \(\Gamma^0+\Gamma^1\) has dimension 16 and is preserved by the other nine gamma matrices. Take \(\beta\) to be a spinor two-form on those nine axes with spinors in this kernel. The trace on \(\beta\) has rank at most \(9\cdot16\), so at least \((36-9)\cdot16=432\) independent such two-forms are trace-free. Each gives a distinct full primitive \(U_3=p\wedge\beta\) that gives zero in the closed quotient. Thus the single primitive \(U_3\) covers at most 3,088 of the 3,520 quotient dimensions at this null momentum. The other primitive type alone has only 1,408 coordinates. If the correction must span this entire quotient at every nonzero momentum using the given two bands, both are needed. This is a target capacity result, not a source auxiliary or supersymmetry closure construction.

## Verification

The [artifact directory](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/) contains the pinned coefficient fixture, exact rational maps, independent minor selections, and the [timelike](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/timelike-verifier.json) and [null Euler](../results/fk_eq40_20261031/physical-fk-unchanged-descendant-prolongation-20261119/null-euler-verifier.json) replay verdicts. The timelike verifier checks the first 63,360 identities and independently recomputes the second-stage 140-by-140 minors. No sampled rank or extrapolation over a finite map inventory is used in this proof.

The [full-curvature origin analysis](physical-fk-unchanged-descendant-origin-20261119.md) does not divide by a momentum component. Its exact first prolongation and explicit origin-supported ordinary potentials distinguish the global mass-shell question from the Euler assertion: the frozen descendant alone does not imply the unsaturated Rarita equation on origin-supported jets.
