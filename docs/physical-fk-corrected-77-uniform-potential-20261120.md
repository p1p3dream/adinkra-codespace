# Actual potential classes in the fixed 77 family on uniform origin jets

20 November 2026. Let \(S=k[p_0,\ldots,p_{10}]\) in characteristic zero and \(B=S/\mathfrak m^N\), \(N\ge1\), where \(\mathfrak m=(p)\). Use the literal corrected 77 frame maps with arbitrary central coefficients and the independent scale of spinor-source parity. Impose the ordinary Euler equations, the unchanged curled matter descendant and both actual uncurled gravity equations. Then **the metric and gravitino are ordinary target gradients in \(B\)**. The only possible nongauge output is a flat three-form in momentum degree \(N-1\), with odd PBW exterior degree at most 15. If the uncurled three-form equation modulo ordinary exterior gauge is also imposed, **all three potential classes vanish**.

This strengthens the [uniform-jet curvature theorem](physical-fk-corrected-77-uniform-origin-20261120.md), which stops at zero curvatures. The statement uses an ordinary target gauge image, not a claim that the corresponding gradient has an independent frozen source lift.

## 1. Quotient each band by the literal gradients

Write \(X_{b,d}\) for central degree \(b\) and PBW exterior degree \(d\). A negative central band is zero. In any band \(b<N\), the potential space and the image of the gauge map from degree \(b-1\) are the same as over \(S\). Denote this actual quotient by an overbar.

The existing uniform theorem gives \(\mathsf R=G_4=R_\psi=0\). Polynomial exactness before truncation gives
\[
 \bar h_b=0\quad(b\le N-3),\qquad
 \bar\psi_b=\bar A_b=0\quad(b\le N-2).
\]
Here the orders of the curvatures are two, one and one, respectively. The first uncurled law has the form \(D_\alpha h+\kappa B_\alpha(\psi)\in\operatorname{im}(p\odot-)\). The constant \(B_\alpha\) sends \(p\epsilon\) to an actual metric gradient, and \(D_\alpha\) commutes with \(p\). At central degree \(N-2\), the only remaining term modulo gradients is exterior insertion into \(\bar h_{N-2}\); the charge contractions came from lower, already pure-gradient metric bands. A PBW vector killed by all insertions is in exterior degree 32, since \(\sum_a \iota_a(e_a\wedge x)=(32-d)x\) in degree \(d\). The fixed parity of the metric is odd, so \(\bar h_{N-2}=0\). For \(N=1\) this band is absent.

## 2. Remove the top spinor and metric

At central degree \(b=N-1\), the reverse uncurled law modulo the spinor gradient has only the term of exterior insertion into \(\bar\psi_b\). The flux \(G_4\) is zero, the lower charge terms act on spinor gradients, and the momentum-linear connection on \(h_{b-1}\) is a spinor gradient. The last assertion is a polynomial identity: for \(h_{\mu j}=p_\mu\xi_j+p_j\xi_\mu\) the antisymmetric connection contraction becomes \(\Gamma^{aj}p_a h_{\mu j}=p_\mu\Gamma^{aj}p_a\xi_j\). Thus \(\bar\psi_b\) is supported only in exterior degree 32.

In the first uncurled law at momentum degree \(b\), the gravitino readout does not contribute in exterior degree 30 modulo metric gradients. It preserves the exterior degree, and only \(\bar\psi_{b,32}\) could be nonzero. The lower metric contractions are already gradients. Therefore all exterior insertions on \(\bar h_{b,29}\) vanish, and \(\bar h_{b,29}=0\).

The frame metric stops in exterior degree 13. Its two higher metric bands \(h_{b,29}\) and \(h_{b-1,31}\) are consequently pure conformal metrics of the independent scale. A conformal metric can be an actual gradient in a surviving homogeneous band only if its coefficient is zero. Indeed the gradient equality in the band holds over \(S\), and taking the full polynomial double curl, before truncation, in a nondegenerate diagonal basis gives an entry proportional to \((\eta_{11}p_0^2+\eta_{00}p_1^2)s\). This polynomial is nonzero, and \(S\) is a domain. Thus \(s_{b,29}=s_{b-1,31}=0\).

The frame gravitino stops in exterior degree 16. The only ways to obtain a gravitino from scale at exterior degree 32 and central degree \(b\) are \(s_{b,29}\) and \(s_{b-1,31}\). The strict scale gravitino has a three-insertion term and momentum-linear one-insertion terms. Achieving exterior degree 32 admits no second momentum contraction. Both inputs just vanished, so the literal \(\psi_{b,32}\) is zero. This proves \(\bar\psi_b=0\). Returning to the first uncurled law, all insertions on \(\bar h_b\) now vanish. Its odd parity again gives \(\bar h_b=0\).

## 3. The three-form boundary and sharpness

For every central band, an exterior degree above 13 in the metric is pure conformal and now known to be an actual gradient. Thus \(s_d=0\) for \(d>13\). The literal frame three-form adds at most three PBW labels to its degree-12 head, and the independent scale adds at most two. Any residual nongauge \(A\) therefore lies in the last central band, with odd exterior degree at most 15. This is a support bound, not a claim that the 77 columns fill that residual space.

Separately impose the uncurled three-form law \(C^{-1}D A+W^2\psi/4\in\operatorname{im}(p\wedge-)\). The \(W^2\psi\) term is an exterior gradient because \(\psi=p\epsilon\) and the two Clifford wedges commute with the central exterior wedge. Lower \(A\) bands are exterior gradients. On the last band the condition becomes exterior insertion annihilating \(\bar A_{N-1}\) for every charge; \(C^{-1}\) is invertible. Only exterior degree 32 could remain, which is disallowed by parity and the bound above.

The parity hypothesis cannot be dropped for the metric conclusion. Set the frame to zero and take the opposite-parity pure scale \(s=p_0^{N-1}D_{\rm top}\), where \(D_{\rm top}\) is the degree-32 PBW word. Exterior insertion is zero and all charge contractions add a momentum and vanish at this band. Hence the matter potentials and \(D h\) vanish, as does the momentum-linear connection. This example satisfies all the equations, including the optional uncurled three-form law. Its nonzero conformal metric nevertheless is not an actual symmetric gradient, by the homogeneous calculation above. It has zero ordinary curvature.

## 4. The same potential bound applies to larger low-degree frames

The [arbitrary-base curvature exclusion](physical-fk-corrected-77-vertex-parity-20261120.md#a-larger-ansatz-must-reach-exterior-degree-28-in-the-frame) extends beyond the fixed 77 columns to every parity-preserving frame of exterior degree at most 27 with the same literal readouts. For these frames, use that result in place of the fixed-family zero-curvature theorem in Section 1. The three frame caps become \(28,30,31\) for \(h,A,\psi\). The proof above only needs the metric cap to be below 29 and the gravitino cap below 32. It therefore still makes \(h\) and \(\psi\) actual gradients on every uniform jet. The remaining flat three-form is now bounded by exterior degree 30, hence at most 29 by odd parity, and the additional uncurled three-form law again kills its class.

Thus when all three uncurled laws are required, a nongauge uniform-jet potential with these literal readouts must have a frame term of exterior degree at least 28. This is a necessary threshold, not an existence claim or a statement about nonuniform jets.

The [grade and gauge replay](../scripts/fk/seal_corrected_77_uniform_potential.py) binds the prior exact operator and checks the boundary grades and an independent small-degree ordinary gauge-rank replay. [Receipt](../results/fk_eq40_20261031/physical-fk-corrected-77-uniform-potential-20261120/sealed.json). Neither the proof nor the replay constructs the absent independent frozen \(K\).
