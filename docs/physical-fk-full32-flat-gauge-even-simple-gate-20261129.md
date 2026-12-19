# A flat Lorentz-covariant gauge quotient cannot carry one reduced active physical simple

29 November 2026.

The directional pairing obstruction extends beyond harmonic or exterior-degree gauge constructions. For a finite, genuinely Lorentz-equivariant polynomial system with strict descended supercharges and an invariant quadratic kinetic, a gauge quotient that is locally free through the nonzero null shell can have only an **even** number of active physical simples if the radical acts trivially on those solutions. The desired ordinary 11D spectrum is one simple, \(128\mid128\), and the radical acts trivially automatically in that case. With an additional regular gauge-descending projection to the ordinary old field quotient, allowing generic null torsion does not evade the obstruction. These are statements about a precisely declared linear polynomial class, not about every possible formulation of off-shell supergravity.

## Hypotheses and the physical pairing

Take finite graded real field modules with polynomial momentum dependences and actual polynomial, Lorentz-equivariant gauge maps. Write \(M\) for the field quotient by that gauge image. The odd charges act regularly and descend strictly on \(M\):
\[
 Q_xQ_y+Q_yQ_x=2\kappa_p(x,y) I.
\]
Strictness on this quotient is enough; it need not hold on the raw fields. Take an even regular quadratic kinetic that annihilates gauge on both sides, is formally self-adjoint in the even sector and skew-adjoint in the odd sector, and obeys the supersymmetry Ward identity. Its fibre is a map \(M_p\to M_{-p}^\vee\), where the dual uses the Ward action. Its kernel is the Euler kernel modulo the actual specialized gauge image, not the kernel of the ordinary curvature map.

Let \(L_\pm\) denote the physical Euler solution submodules at opposite smooth nonzero null momenta, after complexification. In the flat case below the quotient is locally free near those momenta. Assume the radical of the charge form acts trivially on \(L_\pm\). For exactly \(128\mid128\) this follows from the active algebra: at null the active charge matrix has rank 16 and its Clifford algebra is \(\operatorname{Mat}_{256}(\mathbb C)\). Then \(L_\pm\) is a single active simple. Multiplying an odd radical charge by active chirality makes it commute with the active matrix algebra. On one active simple it is a scalar and is square zero, hence vanishes. The finite-dimensional formal symmetry of the kinetic identifies its image annihilator with \(L_-\), so the Ward identity gives an isomorphism
\[
 M_+/L_+\ \simeq\ (M_-/L_-)^\vee
\]
of charge modules. This is the actual pairing tested below.

## A general normal homotopy kills directional cohomology by one quadric equation

Use \(p_+=e_0+e_1\), \(p_-=-p_+\). On \(p(s)=(1+s)e_0+e_1\), the literal charge form on the rank-16 radical at \(s=0\), in the fixed archival radical basis, is \(sI_{16}\). At \(-p(s)\) it is \(-sI_{16}\). The respective normal quadratic equation is a unit times \(s\). This makes it possible to use the same 16 constant radical charge labels along each normal curve. The rank and definite reference form follow directly from the archived half-translation matrix. The resulting complex projective quadric of isotropic **directions in the radical charge space**, not the momentum shell, is smooth and irreducible.

Suppose \(M\) is locally free through the selected nonzero null points. Trivialize it on each normal curve and set \(d(s,y)=\sum_i y_i Q_{n_i}(s)\), with \(y\) the projective radical coordinates. The square is \(\pm s\,b(y,y)I\) in the appropriate chart. In \(d(s,y)=d_0(y)+s d_1(y)+\cdots\), both \(d_0,d_1\) are linear in \(y\); therefore
\[
 d_0^2=0,\qquad d_0d_1+d_1d_0=\pm b(y,y)I.
\]
Form the complex \(\mathcal C^j(M_\pm)=M_\pm\otimes\mathcal O(j)\) on projective radical space with differential \(d_0(y)\), and let \(\mathcal H(M_\pm)\) be its cochain-degree-zero cohomology **sheaf**. The identity shows that the equation \(b\) annihilates this sheaf: for a cycle \(x\), \(b x=\pm d_0 d_1 x\). This is a scheme-theoretic reduced-support statement, stronger than just exactness off the quadric. It uses only the normal Clifford relation on a free module. No decomposition or special readout shape is required.

At a dense open of the reduced directional quadric \(\mathcal Q\), the coherent cohomology sheaf is locally free as a sheaf on \(\mathcal Q\), of some generic rank \(m_\pm\). The rank can be zero. A sufficiently general projective line \(C\simeq\mathbb P^1\) meets \(\mathcal Q\) transversely in two points of this open set and avoids any additional proper support. There the calculation restricts to \(C\) without replacing sheaf cohomology by pointwise kernels. Indeed the cohomology locally has a length-one Cartier-divisor resolution; since \(b\) stays a nonzerodivisor on \(C\), its positive Tor against \(\mathcal O_C\) is zero. One can verify base change directly from the cycle and boundary exact sequences: at a regular local stalk their projective dimensions are bounded, and with cohomology of projective dimension at most one a nonprojective boundary would force ever larger projective dimensions for the successive boundaries. Thus cycles and boundaries are locally free and the Tor calculation gives the stated restriction. The cohomology on the chosen line is pure length \(2m_\pm\).

## Why the opposite generic ranks agree

Covariance at opposite signs is needed, not an assumption that a real proper boost reverses time. For the real boost in the \(0,1\) plane the spin lift is \(\exp(t\Gamma_0\Gamma_1/2)\). In any finite field, gauge-parameter, or charge representation its action along this subgroup is a matrix exponential. The polynomial covariance identities, initially for real \(t\), continue to complex \(t\), and \(t=i\pi\) gives the complex boost negating both \(0,1\) axes and fixing the transverse ones. It takes the **entire** selected plus normal curve to the minus curve. The literal spin lift \(i\Gamma_0\Gamma_1\) was checked against all the gamma and charge bilinears. It carries radical to radical and preserves the projective directional quadric. On the fields and actual gauge it transports the full charge modules, so it also transports their directional complexes and proves \(m_+=m_-\). More generally one can use the complexified Lorentz action on the nonzero null orbit. This step is not asserted for arbitrary unrelated real local frames, smooth-only symbols, or an externally chosen positive-energy projection.

The argument can be carried out on the **full** field quotient rather than constructing a normal family of active matrix corners. At the null point an active charge anticommutes with \(d_0(y)\), so it preserves cycles and boundaries of cochain degree zero. Its active Clifford relations therefore hold on the directional cohomology, and all maps induced by charge-module inclusions intertwine that active matrix algebra.

## The degree and length contradiction

Write \(D=\dim_\mathbb C L_\pm=256a\), where \(a\) is the number of reduced active simples. On the radical \(L_\pm\) has zero differential. Its inclusion therefore induces a map \(\phi_\pm:L_\pm\otimes\mathcal O\to\mathcal H(M_\pm)\). On the good open of \(\mathcal Q\) its generic image rank \(r_\pm\) is a multiple of 256, because it intertwines the split, nondegenerate active matrix algebra. Choose the transverse line to meet the open where each rank is attained. If \(\phi_\pm\) is supported only in smaller codimension, its contribution on such a line is zero. Since the support is reduced, at each of the two points the image length is exactly \(r_\pm\), not a thickness inferred from a pointwise kernel.

The long exact sequence from \(0\to L_\pm\to M_\pm\to M_\pm/L_\pm\to0\) on \(C\) gives an exact torsion submodule \(\operatorname{coker}\phi_\pm\) and torsion-free quotient \(\ker\phi_\pm(1)\) in the cohomology of \(M_\pm/L_\pm\). Put \(m=m_+=m_-\). Their invariants are
\[
 \operatorname{length}_{\rm tors}=2(m-r_\pm),\qquad
 \deg_{\rm free}=D-2r_\pm .
\]
For the second formula the free quotient is the kernel of a length-\(2r_\pm\) quotient of \(L_\pm\otimes\mathcal O_C(1)\), which has degree \(D\).

Under the formal Ward dual, the directional complex is termwise dual with cochain degrees reversed: \(\mathcal O(j)^\vee=\mathcal O(-j)\). The odd dual signs and grading involution preserve the kernels and images after taking the transpose. On the smooth curve termwise duality preserves the torsion length of cohomology (the local Ext-one or Smith factors from the neighboring degree) and dualizes its free quotient. In this complex neighboring cochain degrees differ by an \(\mathcal O(1)\) twist, which leaves the torsion length unchanged. The Ward isomorphism above thus requires equal torsion lengths and opposite free degrees. Hence
\[
 r_+=r_-, \qquad D-2r_+=-(D-2r_-),\qquad D=2r_+.
\]
As \(r_+\) is a multiple of 256, \(a\) must be even. For the one-simple case this would require \(r_+=128\), whereas the only available ranks are 0 and 256. This rejects **every** locally free gauge quotient satisfying the stated hypotheses, including nonsplit and degree-mixing cases, not just the preceding explicit ansatzes.

## Corollary and boundary for a regular old-field readout

At the generic null divisor, localize the central momentum ring at \((q)\). A finite quotient module is the sum, as central module, of a free part and \(q\)-primary torsion \(T\). If it is torsion-free there, it is generically free along the divisor. In the genuinely Lorentz-equivariant polynomial class the free locus is invariant, and the complex group is transitive on the punctured null quadric (extend any null vector to a Witt pair). Thus the quotient is locally free at the two reference nonzero null points and the flat result applies. Exact ordinary fibre dimensions at the reference point extend along this same orbit.

If \(T\ne0\), the regular kinetic kills it because the opposite quotient's central dual is torsion-free. Its specialized \(T/qT\) injects into the fibre and is contained in the Euler kernel. In the target case of one active simple it exhausts that kernel. But a **regular gauge-descending projection** to the ordinary old quotient also kills \(T\), since that target is locally free at the divisor. Consequently this route cannot reproduce a nonzero old physical mode by the regular projection. This use of the old readout is conditional: it does not exclude a presentation in which the physical identification is defined only on solutions and does not descend off shell.

The resulting obstruction to the one-simple \(128\mid128\) target uses finite polynomial Lorentz covariance, strict descended supercharges, an invariant formally paired kinetic, and either local freeness or, for the torsion corollary, the regular old-field projection. It does not address nonlocal symbols, supersymmetry closing only modulo equations, a constrained presentation without a finite polynomial quotient of the kind used here, a solution-only identification of physical modes in a nonflat quotient, or a statement about all possible irreducibility mechanisms. No successful full off-shell lift is claimed.


An independent check gives a second base-change proof: cut to a generic line by successive hyperplanes. At each step choose the defining form away from the associated primes of \(\mathcal H^0\). All adjacent cohomology sheaves are its twists, so multiplication is injective on them as well as termwise in the bundle complex. The long exact sequence of the cut gives cohomology after restriction without any unbounded-complex spectral sequence. Choose the final intersections in the simultaneous constant-rank open for the cohomology sheaves, the physical-inclusion images and their cokernels. The equation \(b\) annihilates the cohomology as a quadric module; no assertion of local freeness or absence of smaller support everywhere is needed. The same independent check confirmed the complex boost on raw covariance identities, the full-field active rank test, and Ward duality on the projective line.

The [null residue and boundary control](physical-fk-full32-null-residue-and-boundary-control-20261129.md) gives a separate dynamical obstruction for a torsion-only kernel and shows what the literal on-shell component system retains when strict off-shell closure is dropped.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-flat-gauge-even-simple-gate-exact.json) authenticates the literal opposite-sign boost, both normal charge symbols, and a compact degree-mixing control of the normal homotopy. The general base-change and Ward-pairing argument is the proof above, not an extrapolation from that control.
