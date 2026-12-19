# Diagonal cancellation requires a closed metric representative

**Correction for the archived transverse cofactor circuit.** The [literal chart test](p05_full32_metric_top_chart-20261203.md) gives a nonzero differential for the raw input and a diagonal residual of 29979 modulo 65521. The cancellation argument below is conditional on closure and cannot be applied to that input. The abstract target dimensions and the definition of the restricted-image test are unchanged.

The [corrected two-path calculation](p05_full32_metric_closed_source-20261203.md) restores closure and all seven diagonal cancellations. The corrected off-diagonal residual is 35984 in raw numerator scale (20442 in finite-comparison normalization), not the historical one-branch value below.

Use the physical metric antifield \(F=\widetilde y_6\) before quotient, in the same finite comparison as the pinned source. In the spinor-parameter convention \(\alpha_v=v^{\mathsf T}C\), \(\Theta_{\alpha_v}=v^{\mathsf T}C\theta\); in particular \(v=e_{16}\) is \(\alpha_v=\theta^1\) as a multiplication operator. Set
\[
 f(v)=-T\left(\Theta_{\alpha_v}F\right),\qquad
 B(v)=K\partial_{\lambda,v}F,\quad K=\tfrac12\theta^{\mathsf T}C\theta.
\]
The sign is that of the prescribed Euler top, not of the raw field primitive. The transverse metric seed is compact invariant of boost weight zero and has only the scalar and symmetric-traceless Lorentz types. The map forming \(B\) is equivariant before quotient and gives an allowed global primitive.

For *every* pure active \(a\), freeze \(v=a\) at \(\lambda=a\). Then \(\partial_{\lambda,v}F=4F\) by homogeneity. The commutator \(q_0\partial_{\lambda,v}=\partial_{\lambda,v}q_0-\iota_v\) gives \(q_0\partial_{\lambda,v}F=(5-1)(q_0F)(a)=0\) at this evaluation, since \(q_0F=0\) on the actual cone. Finally \(q_0K=\lambda^{\mathsf T}C\theta\). Thus \(B_{\rm diag}=-B/4\) satisfies \(Tq_0B_{\rm diag}(a,a)=f(a,a)\). This single scale works on the full diagonal, and the identity before top extraction holds for every pure \(\lambda\) if the spectator is set to that \(\lambda\) **after** taking \(q_0\). The physically normalized \(B\) already includes the metric Euler normalization. In the archived raw transverse numerator scale both sides instead acquire the same \(-1/16\) factor for the unrescaled metric column.

Let \(r=f-Tq_0B_{\rm diag}\). At \(\lambda=e_{16}+i e_{18}\), \(v=e_{16}\), on the literal top word \((1,2,3,4,7,14,31)\), the target is minus the transverse cofactor with \(\theta^1\) removed. The [bound two-column receipt](p05_full32_nonminimal_metric_global_top_two_seeds-20261203.json) supplies the candidate on this same spectator. Over the good prime \(65521\), the raw residues are \(11126\) and \(20726\), respectively. Therefore \(r\) has nonzero entry \(55921\), or \(600\) with the archived metric factor. This excludes the claim that the diagonal-matching column alone is the source match. It does not exclude another allowed column or a coupled solution.

## Restrict the remaining top comparison to the actual diagonal kernel

On the 42-dimensional compact closed top, let \(J\) substitute \(v=\lambda_{\rm act}\), keeping the radical theta word. It commutes with active \(q_0\). The new codomain is the active lambda-five one-form slot times the six radical thetas. Its compact multiplicity is 7, since it has the same character as the previously counted active lambda-five, zero-active-theta slot with one spectator. The next slot, lambda six with no active theta or spectator, has compact multiplicity zero in the one-quadric quotient. The [receipt](p05_full32_nonminimal_metric_diagonal_residual-20261203.json) computes that new multiplicity by the finite Weyl formula.

The map \(J\) onto the 7-dimensional compact closed diagonal codomain is surjective on the unrestricted closed top. In the active hypersurface ring the Koszul homology in active theta degree one is concentrated in lambda degree one, by the one-quadric free resolution. Thus every closed active one-form of lambda degree five is an active \(q_0\)-boundary with primitive of lambda degree four and active theta degree two. Write that primitive as a sum of active lambdas times degree-three primitives; replacing each prefactor by the corresponding spectator coordinate and applying \(q_{0,\rm act}\) gives a closed preimage under \(J\). Exactness of compact invariants permits an invariant preimage. This proves \(\dim\ker J=42-7=35\); it does **not** show that admissible global columns span seven diagonal directions or 35 off-diagonal directions.

The remaining unknown must be in the kernel of the **actual diagonal read of the global image map**. For the \(B\)-only route, if \(G=D P D^*\) is the literal top Gram, its diagonal-preserving restriction has Gram
\[
 G_0=G-GJ^*(J G J^*)^+JG .
\]
Here the inverse is taken only on the image, using the positive compact-form pairing. The formula follows by subtracting the orthogonal projection in the global primitive domain onto the image of \(P D^*J^*\). The analogous coupled map keeps the same \(A_6\) in the \(Y_5\) constraints; those constraints must be imposed before taking the restricted image. No replacement of these global kernels by unrestricted active-slice primitives is made. Neither the projected Gram nor a full-source preimage or dual has been computed.

Checker: p05_full32_nonminimal_metric_diagonal_residual.py.
