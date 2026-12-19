# Opposite-momentum extension comparison for one literal radical

**Result.** The ordinary first-normal pairing lifts to a nondegenerate Ward-compatible comparison of the **actual null extensions for one specified radical**. The unit block is constrained: its value on the crossing partners is fixed by the physical pairing and is nonzero. This does not produce a common comparison for the other radicals, null rotations or all Ward identities, and is not a quadratic action.

## Conventions and the regular identity

Take the opposite traits \(p(\delta)=k-2\delta\ell\) and \(-p(\delta)\) with the same \(\delta\). Write \(W_\pm=J^3_\pm/d_JJ_\pm^2\) over the trait, and denote the saturated equation target with parity shift by \(E_\pm=\Pi S_\pm\). The shifted equation charge is \(-\Pi Q_{S,\pm}\Pi^{-1}\); write it simply as \(Q_{E,\pm}\). Then \(D_\pm:W_\pm\to E_\pm\) is even and intertwines the charges. At the null fibre set \(P_\pm=\ker D_\pm\), \(U_\pm=W_\pm/P_\pm\), and \(C_\pm=\operatorname{coker}D_\pm\). The normal identifies \(P_\pm\) with \(C_\pm\) in this parity convention. Keep fixed the even quotient isomorphism \(b:C_+\to P_-^\vee\) given by the ordinary physical normal pairing.

Select the physical radical label \(c=e_0+e_{15}\) in the archived opposite-label metric. It has \(h(c,c)=2\); the exact graded square on fields modulo genuine gauge is
\[
 Q_\pm^2=\eta_\pm\delta,\qquad \eta_+=2,\quad \eta_-=-2 .
\]
The shifted ambient equation charge has the same square on its own sign. The Ward action on the opposite dual is
\[
 (Q_-^\vee f)(z)=-(-1)^{|f|}f(Q_-z).
\]
Its square is \(-Q_-^2\), so it agrees with the plus-side square after reversal. This fixes the sign in the comparison \(E_+\to W_-^\vee\).

The [first normal](p05_full32_cartan_first_normal_naturality-20261203.md) gives \(H^3(J_R)=0\). Thus \(D\) injects on \(W_R\), which is finite free over the DVR as a submodule of the free target. The same claims hold on the opposite trait by the actual spin-cover descent and opposite comparison; a spin trivialization may be made after faithful scalar extension without changing ranks or solvability of the linear coefficient equations. No Smith choice of bases is used to prescribe an action.

## Literal physical and gauge lifts determine the extension equation

Use the [actual physical and radical primitives](p05_full32_cartan_literal_radical_class-20261203.md), contracted against the selected label \(c\). In their signs \(d_Aw=R X,\ d_Bb_0=\pi X,\ \pi w+Rb_0=d_Bc_0\). Thus
\[
 x=X-d_A\widetilde b_0,\qquad
 g=w+R\widetilde b_0-d_A\widetilde c_0
\]
lie in the ideal, and \(d_Ag=R x\) is a genuine gauge variation, not just a relative one. Active descendants give the same statement on the entire ordinary wave by the sealed brackets. At the opposite sign one can transport the literal identity and transform the radical label accordingly; the receipts give the complete radical tensor. The same identities are then linear over the coefficient field.

Given a lifted actual pullback field representative \(j_\pm\) of a physical null class \(x_\pm\), lift its actual gauge parameter \(g_\pm\) on the trait. The pair \(Q_\pm j_\pm-d_J\widetilde g_\pm\) is divisible by \(\delta\) in the pullback, and defines
\[
 q_\pm=[(Q_\pm j_\pm-d_J\widetilde g_\pm)/\delta]\in W_{\pm,R}.
\]
In this gauge quotient \(Q_\pm q_\pm=\eta_\pm j_\pm\) by the exact square and torsion-free cancellation. Writing \(v_\pm=D_\pm j_\pm/\delta\) in the saturated target with its parity shift, one also has \(Q_{E,\pm}v_\pm=D_\pm q_\pm\). In the following equations take the reductions at null; \(v_\pm\) lifts the first-normal quotient class and \(D_\pm q_\pm\) is in the actual equation image.

For any Ward lift \(\Phi:E_+\to W_-^\vee\), its unit restriction \(\Phi_U\) must obey
\[
 \Phi_U(D_+q_+)([q_-])
   =-(-1)^{|x_+|}\eta_-\,b([v_+])(x_-).
\]
Indeed the left side is the evaluation of \(Q_-^\vee\Phi(v_+)\) on \(q_-\), and \(Q_-q_-=\eta_-x_-\). A splitting change on \(\Phi(v_+)\) adds an element of \(U_-^\vee\), which annihilates \(x_-\), so cannot change this condition. This extracts a unit-block pairing from actual field and gauge lifts. Setting that pairing to zero is not permitted when the corresponding physical pairing is nonzero.

## A lift for this generator

Choose a physical basis on each side, and its partners \(q_\pm\) just constructed. In \(W_-\) the vectors \(x_-,q_-\) form independent \(Q_-\)-pairs. In \(E_+\) the vectors \(v_+,D_+q_+\) form independent \(Q_{E,+}\)-pairs: the \(v_+\)'s project to a basis of \(C_+\), and if \(D_+q_+=0\) then \(q_+\in P_+\), contrary to its nonzero \(Q_+\)-image. Let \(\ell\) be the opposite functional equal to \(b([v_+])\) on \(P_-\), zero on the chosen opposite partners. On these crossing pairs use
\[
  v_+\longmapsto\ell,\qquad
  D_+q_+\longmapsto Q_-^\vee\ell .
\]
It is an isomorphism onto the dual crossing sector and satisfies the Ward rule on both inputs. The checker verifies the two parities and both orientations of the normalized unit entry. When the opposite physical pairing is taken as the graded transpose, the two directed unit entries also have the graded transpose sign on these crossing pairs. This is not a condition verified for any as yet unspecified full action.

For completeness, the comparison can be extended for this one generator over the remaining unit sector. For either of the free regular modules with \(Q^2=\eta\delta\), the null \(Q\)-complex is acyclic: if \(Q u=\delta v\) then \(Qv=\eta u\), and reduction gives \(\ker Q=\operatorname{im}Q\). This applies both to \(W_\pm\) and the shifted equations, and hence to the opposite dual. The selected crossing pairs account for the connecting homology of the two unit modules. One can split off their contractible pairs and use a unit isomorphism between the residual contractible pairs. The numbers of even and odd images match: full dimensions match at opposite momenta, an invertible nonisotropic active charge exchanges the parities of each radical image, and the selected physical simple has balanced parity. This particular completion is only required to intertwine the chosen radical, not the other generators.

The remaining condition is a **single** unit-block isomorphism and extension lift satisfying the equations for all radicals and null rotations at once, with the physical quotient still fixed. The one-generator construction chooses complements and does not prove that common condition. No spin-little-group character equality, Smith basis, unproved measure, or saturated-target dimension count is used as a substitute for it.

[Exact bindings and sign check](p05_full32_cartan_opposite_radical_extension-20261203.json) |
[Checker](../../../scripts/offshell11/p05_full32_cartan_opposite_radical_extension.py).
