# Gate 1: intrinsic polynomial maps cannot supply a level-16 null response

1 December 2026. The result concerns the assigned engineering weight, the actual quartic source, and the strict graded supertranslation module category. It does not assume a global ambient lift.

## Identifying the restriction problem

Put \(R=\mathbb C[p]\), let \(A\) be the finite free Weyl-PBW Clifford algebra of the left covariant \(D\) labels, and put \(M=U/C'\). In the archived regular quantization \(U\) is the right regular \(A\)-module with an even scalar cyclic seed. The physical charge on a homogeneous \(x\) is \(Q_d(x)=-(-1)^{|x|}xd\). A parity-\(e\) supertranslation intertwiner obeys \(LQ_d=(-1)^e Q_d L\), which is equivalent to \(L(xd)=L(x)d\). Since the odd \(d\)'s generate \(A\), these are exactly homogeneous ordinary right-\(A\)-linear maps, with their parity retained. In particular the ambient map \(U\to B^3=P_3\otimes U\) is left multiplication by its value at the cyclic seed. The covariant homogeneous Weyl decomposition is the [previously typed ambient symbol space](scalar-superfield-quartic-pure-spinor-gate1-20261201.md), not a second algebra of right charges.

Here is the relative Frobenius identification. Let \(\tau:A\to R\) extract the top Weyl coefficient in the invariant spin volume. The form \(\tau(a y)\) is perfect over \(R\): below total Weyl degree 32 it is zero, at total degree 32 it is the exterior complementary pairing, and the resulting triangular matrix has determinant a unit. This argument does not invert \(p^2\). With \((f\cdot a)(y)=f(ay)\), the map \(a\mapsto (y\mapsto\tau(ay))\) identifies the regular right module with its coinduced dual, with the top-degree shift. More precisely, use grades \(\deg D=1,\ \deg p=2,\ \deg\theta=-1,\ \deg\lambda=0\) here, leaving \(\lambda\)-degree separate. The scalar cyclic seed has the top-\(\theta\) grade \(-32\); hence \(\tau\) viewed as a functional on \(U\) has grade zero. This absorbs the top-degree shift. For any right module \(L\) the resulting identification
\[
 \operatorname{Hom}_{A}(L,P_3\otimes U)\ \simeq\
 \operatorname{Hom}_{R}(L,P_3\otimes R)
\]
respects engineering weight, Lorentz type, and parity. The inverse is the usual coinduction formula \(\phi\mapsto\bigl(x\mapsto[y\mapsto\phi(xy)]\bigr)\). The top spin determinant is trivial.

Applying this identification to \(0\to C'\to U\to M\to0\) gives the actual restriction cokernel as the parity-odd, weight-13 Lorentz invariant component of
\[
 \operatorname{Ext}^1_R(M,P_3\otimes R).
\]
Indeed after coinduction this is the ordinary restriction sequence over \(R\) and \(U\) is free over \(R\). Taking the fixed homogeneous component and Lorentz invariants is exact in the rational graded category. This identifies the cokernel, without asserting that the global component vanishes.

The stacked polynomial source constraint realizes \(M\) as an image inside a free \(R\)-module. Thus \(M\) is torsion-free, locally free at the generic null divisor, and locally free along the whole punctured complex null orbit by Lorentz transitivity and openness of the free locus. It is also locally free away from the cone: the nonnull rank is constant by Lorentz covariance and homogeneous dilation. In particular the Ext module above is supported at most at the momentum origin. A putative global nonextendable class could still have a local lift whose *weight and covariance* are lost, so support alone does not prove the null-image vanishing. The following fibre argument keeps exactly the missing weight.

## Weight-preserving extension on the null fibre

Fix a nonzero split null vector \(k\). Since \(M\) is locally free there, tensoring the actual sequence embeds \(C'_k\) into \(U_k\) as a right Clifford submodule. This is the specialized polynomial source, not a recomputed null constraint kernel. The [charge-six endpoint calculation](scalar-superfield-quartic-pure-spinor-gate1-20261201.md) gives \(C'_k\subset J_{\rm rad}^{13}U_k\). At this fibre, the Clifford algebra \(A_k\) remains Frobenius by the same PBW pairing, despite its degenerate quadratic form. Coinduction over the residue field shows that restriction
\[
 \operatorname{Hom}_{A_k}(U_k,P_3\otimes U_k)
 \longrightarrow
 \operatorname{Hom}_{A_k}(C'_k,P_3\otimes U_k)
\]
is surjective without any grading demand: extend the underlying field-valued functional and coinduce it back. Parity can be preserved.

The relevant grading demand can now be imposed as a torus character. For the split longitudinal boost \(g(z)\), \(g(z)k=z^2k\); radical \(D\) labels have boost weight \(+1\), and active labels \(-1\). Combine the boost action with the algebraic grading action \(p\mapsto z^2p,\ D\mapsto zD\) (and \(\lambda\) grading weight zero in the convention above). On a polynomial function of momentum the combined pullback evaluates at \(g(z)^{-1}z^2p\), so it fixes the fibre at \(k\). On the Clifford algebra it weights each radical label by \(2\) and each active label by \(0\). On \(P_3\) it gives a monomial with \(b\) radical-dual \(\lambda\)'s weight \(3-2b\), using the contragredient labels; the pure-spinor ideal is stable. The common cyclic-seed character cancels in the ambient endomorphism action.

Both \(C'_k\) and the restriction map are stable under this torus because the source equations are covariant and homogeneous. A Lorentz-equivariant homogeneous polynomial \(j:C'\to B^3\) of engineering weight 13 therefore specializes to the torus character 13 in the target Hom. The finite-dimensional fibre restriction map is torus-equivariant and surjective. A preimage of this character has a character-13 component that still lifts \(j(k)\). This uses semisimplicity of the torus, not a globally covariant splitting of \(C'\hookrightarrow U\). Taking the homogeneous parity component retains the prescribed parity as well.

On the ambient side a symbol with \(l\) radical \(D\)'s and \(b\) radical-dual \(\lambda\)'s has this character precisely when
\[
 2l+3-2b=13,\qquad l=b+5\ \ge 5.
\]
Thus the fibre lift acts by left multiplication in \(P_3\otimes J_{\rm rad}^{5}\). It annihilates \(C'_k\), since \(C'_k\subset J_{\rm rad}^{13}U_k\) and \(J_{\rm rad}^{17}=0\). Consequently \(j(k)=0\) for **every intrinsic polynomial map** of the assigned weight and Lorentz/charge type, regardless of whether the global restriction class is zero. Covariance transports the result throughout the punctured null orbit.

## Consequence for Gate 1

No class of the actual restriction cokernel can supply a nonzero null \(84\) in this assignment. The image vanishes before the tests of closure, exactness, or \(j|_{G'}=dh\), so there is no candidate representative or nonzero dual row to promote. This excludes both ambient and intrinsic polynomial maps in the declared strict category. It does not compute the origin-supported global Ext component. Its exact dimension would require the homogeneous relation matrix for generators of the actual \(C'\) (equivalently the corresponding graded syzygy presentation of \(M\)) in the component selected by the relative trace. That origin calculation cannot change the nonzero-null conclusion. A comparison that intertwines charges only up to \(d\)-homotopy, rather than as a module map, is not covered by this restriction problem. No new engineering weight, large solve, or GPU job was used.
