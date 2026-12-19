# The two-copy line fails the Spin(10) covariance gate

29 November 2026. This tests the actual massive little group at \(p=e_0\), without invalidating the [noncovariant polynomial line witness](physical-fk-full32-polynomial-timelike-line-20261129.md). It separates type availability from the invariant kinetic and cross-arrow problem.

## 1. The old field types and the little-group action on a Clifford carrier

The real 32-dimensional charge module complexifies under \(\operatorname{Spin}(10)\) as \(S_+\oplus S_-\), with \(S_-\simeq S_+^\vee\), both complex 16-dimensional. The minimal real full-32 Clifford module has total dimension 65,536. Its canonical little-group action complexifies to \(\Lambda^\bullet S_+\), with even and odd exterior degree as its parities; the determinant twist is trivial on the connected semisimple group. A compatible action on multiple copies differs from this lift by a real representation \(M\) of \(\operatorname{Spin}(10)\) on the Clifford multiplicity space: the quotient of the two charge-intertwining group actions commutes with the full Clifford algebra, which is the full matrix algebra on the minimal carrier. One may also split \(M\) into unreversed and parity-reversed copies; the tests below account for both possibilities.

On the actual old gauge quotients, the spatial bosons are \(1+54+120\), and the spatial gravitino is \(16_++16_-+144_++144_-\) after complexification. These are the spatial trace, traceless symmetric metric and three-form, and the spatial gamma trace and gamma-traceless vector-spinor. The [exact checker](../scripts/fk/seal_component_full32_spin10_branching.py) constructs the exterior Fock characters from all 16 half-spin weights in doubled \(D_5\) coordinates, then uses all 1,920 Weyl terms to extract highest-weight multiplicities. Independent character controls recover \(1+54\) in \(\operatorname{Sym}^2 V_{10}\) and \(16_\mp+144_\pm\) in \(V_{10}\otimes16_\pm\).

For an unreversed scalar copy the old even occurrences \((1,54,120)\) are \((2,0,2)\); the old odd \((16_+,16_-,144_+,144_-)\) occurrences are \((1,1,0,0)\). The missing \(54\) and both \(144\) are absent in both Fock parities. Thus the two-copy line cannot be made into a compatible little-group representation keeping the old field types. A real two-dimensional multiplicity cannot carry a nontrivial \(\operatorname{Spin}(10)\) action.

## 2. Minimum for old-type occurrence is 55

Exact Weyl dimension enumeration through dimension 65 gives only \(1,10,16_+,16_-,45,54\) as complex irreducibles. This is exhaustive at that bound by monotonicity of the Weyl factors in the dominant Dynkin labels. The non-real half-spin irreps must occur in conjugate pairs for a real multiplicity. Convolving the Fock characters with each candidate shows that only \(54\) can produce the required old \(54\) at these sizes, in either parity. Multiplicity \(54\) alone lacks the old scalar and both old \(16\)'s. The real multiplicity
\[
 M=1\oplus54=\operatorname{Sym}^2(V_{10})
\]
has dimension **55** and has all old types: even \((2,5,6)\) and odd \((1,1,4,4)\) in the target order. This is the minimum for occurrence, not for a supersymmetry realization.

The actual old forms confirm that there is signed kinetic room at 55. The normalized \(4K_*\) has eigenvalue \(-9\) on the spatial trace, and \(E_*\) has eigenvalue \(-9\) on the embedded spatial gamma trace \(Y(\chi)_j=\Gamma_j\chi\). The authenticated full inertias show all old \(54+120\) and the \(144\) pair are positive on the respective complementary spaces. A multiplicity form negative on \(1\) and positive on \(54\) therefore gives a possible signature assignment by type. It does not yet implement the old cross arrows.

## 3. A cross-Gram obstruction raises the uniform-kinetic lower bound to 65

Here impose the uniform line mechanism \(B(t)=\widehat B\), \(F(t)=t\widehat F\), \(K_B(t)=t^2G_B\), \(K_F(t)=tG_F\), with invariant symmetric \(G_B,G_F\) and an orthogonal old compression reproducing the authenticated old forms and both old arrows. Then at \(t=1\) the Clifford maps are self-adjoint for the form \(G=G_B\oplus G_F\). Relative to the positive invariant Clifford metric, this form comes from a symmetric form on \(M\). It also has to be \(\operatorname{Spin}(10)\)-invariant. These are the assumptions of the invariant uniform-kinetic line mechanism, not assumptions on every possible pair of timelike fibers.

If the type screen passes with real \(\dim M\le64\), \(M\) must be one \(54\) plus only trivial copies. Indeed the only other allowed nontrivial type small enough to append to 54 is a vector of dimension 10, but \(54+10\) contains no old scalar in either Fock parity. The old \(54\) and old gamma-traceless \(144_\pm\) must therefore lie entirely in the \(54\)-multiplicity Clifford summand. The invariant form is definite on that summand, and its sign is positive because the old metric \(54\) is positive.

Let \(i_B,i_F\) be the proposed isometric old embeddings, \(P_F\) the signed orthogonal old projection, and \(x\) a real charge. The actual old \(F_x\) maps the old metric \(54\) into the old gamma-traceless \(144_++144_-\): this is checked on all 55,296 exact gamma-trace cells. The reverse scalar-to-gamma-traceless boundary is likewise zero on 10,240 cells. For \(h\) in the old \(54\), the authenticated old adjoint and old bosonic closure give
\[
 E_*(F_xh,F_xh)=K_*(h,B_xF_xh)=\|x\|^2 K_*(h,h).
\]
Thus both \(\Gamma_x i_B h\) and its prescribed old projection \(i_F F_x h\) have the same norm. They lie in the positive definite \(54\)-multiplicity summand. The orthogonal remainder must be zero, not merely isotropic. This forces the literal charge-image equality \(\Gamma_x i_Bh=i_FF_xh\) for all \(x,h\) in these spaces.

Complexify and choose \(h\) highest of weight \(2e_1\). All weights of \(V_{10}\otimes(S_+\oplus S_-)\) have first coordinate at most \(3/2\). Every complex charge of weight with first coordinate \(+1/2\) must therefore annihilate \(i_Bh\): its image would have first coordinate \(5/2\), absent from the required old odd space.

In the Fock carrier these 16 charge directions are the eight creation operators in first-coordinate-positive modes and the eight contractions dual to first-coordinate-negative modes. Their joint kernel is the unique exterior occupation line with all eight positive modes occupied and none of the negatives. Its weight is \(4e_1\), which the exact weight enumeration checks, and no Fock weight has first coordinate above 4. Thus \(i_Bh\) must be this line tensored with a multiplicity vector of weight \(-2e_1\). For the simple root \(\alpha_1=e_1-e_2\), the Fock factor is killed by raising (it is already at maximal first coordinate), while raising on the multiplicity factor is injective at coroot weight \(-2\) by the finite-dimensional \(\mathfrak{sl}_2\) strings. Consequently the tensor cannot be highest. This contradicts the required equivariant embedding.

Thus **real multiplicity at least 65 is necessary for this uniform orthogonal Gram construction**, while 55 is the separate type-occurrence threshold. The first remaining type candidate includes \(1+10+54\). It has the option of a negative vector-multiplicity sector supporting gamma-traceless fields and hence genuine indefinite leakage, which is unavailable in the excluded range. No compatible cross-Gram solution is claimed for it. For a subsequent embedding, the map \(C\otimes B_{\rm old}\to F_{\rm full}\) generated by \(\Gamma_x i_B\) must have every kernel relation respected by the authenticated old \(F\) contraction, using the same embeddings as the pullback forms. Size and occurrence alone do not establish that.

## 4. A fixed mixed Gram constraint for the 65-dimensional candidate

Set \(M=1_-\oplus10_-\oplus54_+\), with negative invariant form on the scalar and vector multiplicities and positive on the traceless metric multiplicity. The old scalar can only embed through \(1_-\). The full image of this scalar under \(C\) lies in the scalar-multiplicity spinor trace space in Fock degrees 1 and 15. The physical scalar also maps entirely into its old gamma trace and saturates the norm by \(B_xF_x=\|x\|^2I\). Both branches that support the gamma trace (\(1_-\) and \(10_-\)) are negative definite, so the same orthogonal norm argument applies with reversed sign. It pins the entire old spinor trace to the scalar-multiplicity Fock trace. In particular it has no component in \(10_-\).

The old three-form \(120\) has no vector-multiplicity sector; it can lie in \(1_-\) and \(54_+\). In the scalar-multiplicity Fock space the \(120\)'s occur precisely in exterior degrees 2 and 14. Summing the squared projections of \(\Gamma_a\) onto degrees 1 and 15 over the 32 orthonormal real charge directions gives four times the squared norm on this \(120\) space: for each of the 16 complex oscillator pairs the two real directions contribute twice the contraction or creation norm, and the relevant occupation or vacancy number is two.

The actual archived \((Y^{\mathsf T}F6_{A_3})\) trace contraction, stacked over the real charges and old spinor coordinates, has exact Gram \(32I_{120}\), checked on all 14,400 entries. Using \(Y^{\mathsf T}Y=10I\), \(E_*Y=-9Y\) and physical \(F=F6/6\), the summed negative trace norm on the old three-form equals \(4I_{120}/5\). Thus the **same** embedding must pull back the two multiplicity branches with signed norms
\[
 G_{1_-}|_{A_3}=-\tfrac15 I_{120},\qquad
 G_{54_+}|_{A_3}=+\tfrac7{10} I_{120},
\]
where the sum is the authenticated old \(K_*|_{A_3}=I_{120}/2\). This uses the old cross-arrow data to constrain the old action, so the three-form cannot simply be placed in the positive branch. It does not determine the remaining \(144\) embeddings or solve the rest of the shared Gram equations.

The later [exact W65 Gram construction](physical-fk-full32-spin10-w65-uniform-line-20261129.md) supplies those embeddings for this candidate, using both signed branches and the same actual trace map.

[Receipt](../results/component_euler_action_signature_20261129/full32-spin10-branching-exact.json). The numerical receipt checks weights, actual old kinetic signs and old-arrow projections; the positive-summand and highest-weight argument is the obstruction. It does not exclude nonuniform kinetic jets, larger indefinite multiplicities, or all Lorentz-covariant auxiliary architectures. No eleven-variable or nonzero-null lift, irreducibility result, or independent frozen F/K claim follows.
