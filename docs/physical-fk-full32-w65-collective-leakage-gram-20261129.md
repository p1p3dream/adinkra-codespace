# The W65 shared embedding has a nondegenerate collective leakage Gram

29 November 2026.

The [exact W65 timelike embedding](physical-fk-full32-spin10-w65-uniform-line-20261129.md) satisfies the all-charge isotropy requirement on each real charge slice, but its **joint** metric leakage is not isotropic. The exact joint signed Gram has inertia **\(1440,288,0\)**. For each nonzero real charge the leakage on all the old even fields has rank **174** and is totally isotropic. These are statements about the shared embedding and actual archived arrows, not a new Lorentz lift.

## Actual remainder and polarized condition

At the normal timelike reference momentum, let \(i_B,i_F\) be the known isometric old embeddings in the W65 signed Clifford module. Let \(P_F\) be its signed orthogonal projection back to the authenticated old fermions. For charge \(x\) define the auxiliary fermion remainder
\[
 A_x h=(1-i_F P_F)\Gamma_x i_B h=\Gamma_x i_B h-i_F F_x h .
\]
The second equality uses the **same** actual old forward arrow realized by the shared Gram construction. The remainder is in the true kinetic orthogonal complement to the old fermions.

The full Clifford identities and the signed adjoint give the symmetric product \(2\langle x,y\rangle K_*\) on the full charge images of the old bosons. The authenticated bosonic closure on the old timelike gauge quotient and its old adjoint give the same product on \(F_x,F_y\). Subtraction gives
\[
 A_x^{\mathsf T}G_{\rm aux}A_y+
 A_y^{\mathsf T}G_{\rm aux}A_x=0
\]
for every pair of real charges, not just the diagonal. Thus each individual \(A_x\) image is totally isotropic. This is an identity of the actual signed forms, not a requirement imposed after independently choosing the embeddings.

## Exact fixed-charge rank on all old even fields

The old scalar is in the pinned vacuum/trace branch: its charge image is exactly the corresponding embedded old gamma trace, so \(A_x\) vanishes on the old scalar for all \(x\). The complementary old \(54\oplus120\) subspace is positive definite. For any real \(x\ne0\), the original bosonic square and action adjoint show
\[
 E_*(F_xh,F_xh)=\|x\|^2 K_*(h,h)>0
\]
on nonzero \(h\) in that positive subspace. Therefore projection of \(F_x\) to the old gamma-traceless vector-spinor is injective there: an image lying only in the negative trace sector cannot have positive norm.

On the W65 embedding the old bosons have no vector-multiplicity \(10_-\) component at all. The full \(\Gamma_x i_B h\) has none either, whereas the embedded old gamma-traceless vector-spinor has the nonzero negative \(10_-\) part with squared norm magnitude five. Thus on projecting \(A_x h\) into that vector branch one obtains precisely minus the injective gamma-traceless image of \(F_x h\), followed by its known isometric embedding scaled by \(\sqrt5\). This proves injectivity on the 174-dimensional positive old even subspace. With the scalar killed, the rank is exactly 174 for **every** real \(x\ne0\). Its image supplies an actual 174-plane of zero signed self-pairing in the auxiliary sector.

## Joint Gram on the metric and all charges

Let \(\mathcal D=C_{\rm ch}\otimes H_{54}\) with the positive tensor form: the ordinary timelike charge metric and the old traceless-metric kinetic. Set
\[
 T_m(x\otimes h)=\Gamma_x i_Bh,\qquad
 F_m(x\otimes h)=F_x h,\qquad
 A_m=T_m-i_F F_m.
\]
The metric embedding in W65 factors as a single real scalar Fock vacuum pair tensored with the \(54_+\) multiplicity. On that normalized vacuum pair, \(x\mapsto\Gamma_x\psi\) is an isometry by the real Clifford relation and adjointness. Thus \(T_m^\dagger T_m=I_{\mathcal D}\) on the **whole** charge tensor product, not merely on decomposable tensors. Here the adjoint to the full odd module uses the signed pairing; the metric charge image lies in the positive branch.

The archived \(F_m\) lands wholly in the old gamma-traceless positive space \(R_{288}\). It has the exact normalization
\[
 F_m F_m^*=6I_{R_{288}}.
\]
One way to see the coefficient is to use \(\operatorname{Spin}(10)\) equivariance and the old isometry for each unit real charge. The target is a real irreducible gamma-traceless module, so the positive symmetric endomorphism is scalar; its trace is \(32\cdot54=1728\), and the target dimension is 288. The receipt also checks the **literal** matrix identity: in the 320 spatial vector-spinor coordinates the gamma-trace embedding \(Y\) satisfies \(Y^{\mathsf T}Y=10I\), and the projected Gram is \(6(I-YY^{\mathsf T}/10)\). It uses all 32 archived \({\rm FB6}\) metric operators and the exact inverse symmetric trace-free metric, with the factor of six removed at the end.

Orthogonality of the remainder and the old embedded fermions now gives
\[
 A_m^\dagger A_m=I_{\mathcal D}-F_m^*F_m .
\]
On the 1440-dimensional kernel of \(F_m\) this is \(+1\); on the 288-dimensional image of \(F_m^*\) it is \(-5\). Therefore the joint leakage map is injective on all 1728 metric-charge directions and its signed form has inertia \(1440,288,0\). In particular the joint trace-free metric leakage alone needs at least 288 negative auxiliary fermion directions, although every one-charge image is totally isotropic. The joint pairing is a nontrivial skew-in-charge and skew-in-metric-field tensor; it cannot be replaced by an assumption that all charge images lie in a common isotropic space.

No new embedding or amplitude choice is required for this calculation. The exact [receipt](../results/component_euler_action_signature_20261129/full32-w65-leakage-gram-exact.json) checks 102,400 literal Gram cells and 56,320 trace-free cells using only the old field blocks. The fixed-charge and collective conclusions follow from the common W65 embeddings and the factorization above. They do not establish any new Lorentz charge continuation, null dynamics, or off-shell completion.
