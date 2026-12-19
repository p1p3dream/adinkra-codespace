# A paired kinetic on the quartic scalar quotient fails the null-wave test

1 December 2026. This tests a concrete quadratic kinetic on the same quartic scalar source and the same actual gauge. It changes no hypothesis of the strict paired-wave obstruction.

## Kinetic and gauge

Use \(s=p^2\), \(C'=C_\sigma\cap\ker(B^2-36s)\), \(G'=\ker(F|_{C'})\) and the actual gauge quotient \(E=C'/G'\simeq I'\). Keep either archived sign branch throughout, at both momentum signs. Here \(F\) is the normalized rank-120 derivative operator, \(F^2=s^8F\), and \(A=\Omega_{16}(D)/256\) is its primitive Weyl scalar. Consider the polynomial operator
\[
J=\frac{A+660s^4}{1320}.
\]
This is an actual local operator, not division by a vanishing scalar on raw fields. On the constrained source it satisfies \(F=s^4J\). Indeed, in the [archived rank-120 formula](adynkra-11d-scalar-120-mass-shell-factor-proof-20260913.md) one may substitute \(B^2=36s\) on \(C'\): the \(E_6\) factor becomes \(87178291200s^8\), and the \(H\) factor becomes \(-645120s^4\), with \((-135135)(-645120)=87178291200\). The substitution on \(A C'\) is valid since \([A,B^2]=0\). The normalization is \(115075344384000=1320\cdot87178291200\). Thus \(J\) is the restriction of the explicit polynomial after cancelling the four charge-six powers of \(s\) in \(F\). No assertion is made that it is a maximally normalized bilinear form on the quotient. Since the ambient module is torsion-free, its restricted kernel is exactly \(G'\).

Define the opposite-momentum Berezin pairing \(\mathcal B(x_-,y_+)=[x_-y_+]_{\theta^{32}}\) and the proposed kinetic by
\[
K_J(p)([x_+])([x_-])=\mathcal B(x_-,J(p)x_+).
\]
This pairing is perfect on ordinary raw scalar superfields, Lorentz invariant and graded symmetric under exchange of the opposite fibres. In the Fourier convention, integrating \(D\) across this pairing gives the opposite-momentum \(D\) with the super integration-by-parts sign: the momentum terms cancel in the total product. For an even Weyl degree \(r\), the reversal sign \((-1)^{r(r-1)/2}\) combines with the same integration sign to give \(+1\). In particular \(A\) is formally self-adjoint in this pairing, and the even momentum factor \(s^4\) is unchanged. Thus \(K_J\) has graded formal symmetry (even symmetric, odd skew). The same super integration identity for \(Q\), and commutation of the even \(D\)-symbol \(J\) with \(Q\), give the strict Ward identity. Both gauge slots vanish: on the right by \(J G'=0\), and on the left by formal adjointness and the opposite gauge equation. This defines a regular map \(E(p)\to E(-p)^\vee\).

The kinetic is nondegenerate generically on that quotient. If \(x_+\) is not gauge after inverting \(s\), then \(Jx_+\ne0\) and lies in \(\operatorname{im}F(p)\), on which \(F\) acts by \(s^8\). The normalized \(F\) is itself formally self-adjoint: the Weyl scalar \(B\) has the same integration property, the coefficients use only \(s\), and its even powers commute with \(A\). Choose a raw opposite \(z_-\) pairing nontrivially with \(Jx_+\), then take \(x_-=F(-p)z_-\in C'(-p)\). The kinetic evaluation is \(s^8\mathcal B(z_-,Jx_+)\ne0\). The two quotient ranks agree, so generic injectivity suffices.

## Bound on the actual null kernel and its crossing

The [primitive source](scalar-superfield-quartic-source-null-readout-20261201.md) \(c(s)=u_{13}+s u_{11}+\cdots+s^5u_3\) satisfies \(F c=s^8c\), hence \(Jc=s^4c\). The row of the kinetic on this primitive quotient class therefore vanishes to order at least four against every actual opposite source lift. The same holds for each active-Clifford descendant by Ward intertwining. Let \(W\) be their null span in \(\bar E\). The reviewed intrinsic quotient maps \(W\) isomorphically to the active physical simple, so \(W\subset\ker\bar K_J\) has dimension \(128\mid128\), and the normal crossing vanishes on \(W\). Here the normal crossing means the restriction of the first normal coefficient of the kinetic to opposite null Euler kernels. An order-four vanishing is enough to kill it independently of the choice of regular opposite lift.

### The full radical evaluation gives sixteen additional copies

Use the fixed split \(p(s)=k+(s/2)n\) frame. Its transverse \(\operatorname{Spin}(9)\) fixes both null legs and preserves the active and normal charge blocks separately. In the [pinned active Morita convention](constrained-construction-rank120-image-sheaf-audit-20260913.md), the radical charge **labels** form the irreducible \(16\) of this transverse group, and \(W\) has one even invariant Morita generator, the reduced odd-\(N\) scalar of \(c\). Radical PBW parity is not the total Morita grading. Thus \(W\) is stable under transverse rotations, with the active action transported by the same transverse group.

Put \(R_{\bar 1}\) in odd parity and form the even evaluation
\[
\Phi:R_{\bar 1}\mathbin{\widehat\otimes} W\longrightarrow \bar E,\qquad
r\otimes w\longmapsto \bar Q_r w.
\]
The active odd action on the domain is \(Q_a(r\otimes w)=-r\otimes Q_a w\). This makes \(\Phi\) active-linear since \(\{Q_a,\bar Q_r\}=0\) at null momentum. For a transverse rotation \(g\), charge covariance is \(g\bar Q_rg^{-1}=\bar Q_{gr}\), so \(\Phi\) also intertwines the diagonal \(\operatorname{Spin}(9)\) action. Equivalently, swap the tensor factors with the graded sign so that the active Clifford algebra acts on \(W\) in the usual way; the compensated Morita multiplicity is then just the single odd irreducible \(R_{\bar 1}\). The domain has no proper nonzero submodule stable under both the active Clifford algebra and the transverse group.

To see \(\Phi\ne0\), take one normal charge with \(Q_n^2=s b\), \(b\) a unit. The [reviewed normal identity](scalar-superfield-quartic-source-null-readout-20261201.md) gives \(\ker\bar Q_n=\operatorname{im}\bar Q_n\) and the head kills that space. Since the head is injective on \(W\), \(\bar Q_n W\ne0\). Joint irreducibility of the domain now forces \(\Phi\) to be injective. This step uses the full transverse covariance and does not count sixteen independent images from a one-charge rank alone. The head kills every radical image; therefore \(\operatorname{im}\Phi\cap W=0\).

Ward intertwining yields order-four vanishing of \(K_J\) on lifts of \(\Phi(r\otimes w)\) obtained by applying the regular charge \(Q_r(s)\) to an active lift of \(w\). Thus \(W\oplus\operatorname{im}\Phi\) lies in the Euler kernel and in the right kernel of its first crossing. The parity shift in the radical factor swaps the even and odd \(128\) of each active copy, so \(\operatorname{im}\Phi\) contributes \(16\cdot128\) in **each** parity. Including \(W\) gives the stronger lower bound **\(2176\mid2176\)**. This sharpens the earlier two-copy lower bound, conditional on the reviewed intrinsic head with its archived inputs. It is not the total nullity, a count of radical-trivial submodules, or a count of propagating poles. In particular this kinetic does not give the literal \(128\mid128\) old wave, even for a solution-only comparison.

## Which hypothesis changes?

None. The actual quotient is finite and torsion-free at the generic null divisor, hence locally free along the punctured null orbit by Lorentz covariance. Charges close strictly on it, and \(K_J\) is regular, Lorentz covariant, formally paired, and Ward invariant. The [strict paired-wave obstruction](physical-fk-full32-flat-gauge-even-simple-gate-20261129.md) therefore remains applicable to any kinetic on this quotient with those hypotheses, not only \(K_J\). Merely requiring a comparison on Euler solutions does not change a hypothesis. A proposal departing from strict closure on the actual quotient would be a different formulation and would need to supply its own fields, gauge, kinetic, and equation homotopies. This calculation provides none of those changes. No scan or GPU job was needed.
