# The W65 auxiliary-even height shift fails the odd boost identity

30 November 2026.

Raising only the auxiliary even fields gives a genuine polynomial Clifford system on the free timelike line. It gives derivative terms in the odd-to-even return \(B\), but leaves the opposite arrow \(F\) momentum-independent on all auxiliary even inputs. With intrinsic old and auxiliary Lorentz fields kept in separate summands and ray-homogeneous split gauge images, this cannot extend covariantly even to the timelike open set. The obstruction holds **even if** new raw old-gauge tail counterterms could repair the origin.

## Only 175 even source directions can contribute a positive-degree \(F\) derivative

Let \(P\) be the projection onto the \(175\)-dimensional old even quotient, and \(A=1-P\). The specified free-quotient height shift on \(p=t e_0\) is
\[
 b_a(t)=(P+tA)\widehat B_a,\qquad
 f_a(t)=\widehat F_a(A+tP).
\]
This follows by conjugating the original line by \(P+tA\) on its even free quotient and retaining the odd frame. The old compressed arrows and formal kinetic blocks are as before, with the auxiliary even kinetic changed to \(-G_{\rm aux}\). The earlier literal raw version has a nonzero constant tail \(-2\) on an auxiliary-source diagonal square, outside the actual \(t\)-times old gauge. That single counterexample does not by itself exclude new tail counterterms.

Now assume a polynomial raw lift into finite fixed Lorentz representations, allowing covariance only on the quotient. Assume that the old and auxiliary raw fields are Lorentz direct summands, and that the two actual gauge images stay split and unchanged as subspaces under positive ray rescaling. These hypotheses hold in the repaired fixed-character presentation on the nonnull set. The comparison of homogeneous degrees applies to \(F\) just as to \(B\): descent and quotient covariance separate by degree because the quotients do not change along a ray. The degree-zero \(F\) therefore has a constant raw representative. Every induced degree above one vanishes at \(e_0\) for every charge, hence vanishes on the future timelike open by covariance and scaling.

The degree-one induced \(F\) vanishes on the **entire auxiliary even quotient** at \(e_0\). Lorentz covariance carries the same vanishing to every timelike point because the auxiliary direct summand and its quotient are invariantly distinguished. Choose fixed raw transverse complements near the base point, separately in the old and auxiliary summands. In these quotient charts the degree-one \(F\) is identically zero on the fixed auxiliary input coordinates. Its first derivative in any boost direction therefore has rank at most \(175\) for each charge. This assertion concerns the derivative of the induced map, not separately its projected raw derivative; pure-gauge derivatives can cancel against the motion of the projection.

## Apply the Clifford first-jet identity in odd parity

At \(p=e_0\) write the effective maps as \(F_a,B_a\) and their first boost derivatives as \(\dot F_a,\dot B_a\) in fixed raw complements. Keep the charge labels fixed. If the normalized Clifford coefficient is \(\kappa_{ab}(p)\), then \(F_aB_a=I\) at \(e_0\), and differentiating eliminates \(\dot B_a\):
\[
 \dot B_a=B_a(\dot\kappa_{aa}I-\dot F_a B_a).
\]
For distinct \(a,b\), let \(L=F_aB_b\), so \(L^2=-I\). The odd polarized equation becomes
\[
 2\dot\kappa_{ab}I-(\dot\kappa_{bb}-\dot\kappa_{aa})L
 = \dot F_a B_b+\dot F_b B_a+L\dot F_a B_a-L\dot F_b B_b .
\]
The left side is invertible whenever the off-diagonal coefficient or diagonal difference is nonzero. The authenticated translation chart supplies such a charge pair on each spatial axis.

For the constant raw part \(F_0\), all induced derivatives have image in the common tangent image of the odd gauge graph, of dimension at most \(g_F\). Each of the two remaining derivatives has rank at most \(175\) by the old even support calculation. Thus the right side is contained in \(W+LW\), where \(\dim W\le g_F+350\). Invertibility requires
\[
 n_F\le 2(g_F+350).
\]
For the [minimum W65 moving gauge](physical-fk-full32-w65-minimum-moving-gauge-20261130.md), \(n_F=2{,}129{,}920\) and \(g_F=64\). The bound is \(828\), a shortfall of \(2{,}129{,}092\). The earlier larger even character repair has the same odd gauge rank, so it fails the same test. The exact raised line would need at least \(1{,}064{,}610\) odd gauge directions under the split homogeneous assumptions, regardless of the even gauge budget.

Repairing an individual raw tail or adding transverse \(F\) terms that vanish on the specified line cannot fix this. A changed line at this gauge budget must supply genuine auxiliary variation of \(F\) as well as of \(B\), or change the split or ray-homogeneous gauge assumptions. This is not an exclusion of arbitrary changed heights, momentum-dependent line frames, or a result on the nonzero-null spectrum.

The [receipt](../results/component_euler_action_signature_20261129/full32-w65-raised-even-odd-budget-exact.json) binds the translation and character inputs. The [checker](../scripts/fk/seal_component_full32_raised_even_oddbudget.py) also tests the odd polarized identity and a wrong cross sign in a compact exact control.
