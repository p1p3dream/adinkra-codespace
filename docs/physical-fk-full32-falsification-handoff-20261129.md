# Falsification handoff: finite strict gauge obstruction and a positive strict control

29 November 2026.

The 11D calculation rules out a specified linearized off-shell class, not every formulation. A new finite **strict** polynomial model in \(1+1\) dimensions checks the direction of implication: it has genuine simple massless wave poles, and the physical sector contains **four** reduced active Clifford simples. It satisfies the directional length and degree test rather than being incorrectly rejected by it. The control is an explicit quadratic action, not a set of on-shell equations or an inserted zero-action spectator.

## Claim to audit

Consider a finite graded real field module at the linearized level, with regular polynomial momentum operators, actual polynomial gauge images, and genuine Lorentz equivariance. Suppose supercharges descend to the gauge quotient and close **strictly** on it before any Euler equation is imposed. Suppose also there is a regular invariant quadratic action, formally paired at opposite momenta, and the target null Euler quotient consists of exactly one ordinary \(128\mid128\) active simple with the ordinary wave residue.

At a smooth nonzero null point the active charge rank is 16. After complexification its Clifford algebra is \(\operatorname{Mat}_{256}\), so a \(128\mid128\) multiplet is one active simple. Its radical action automatically vanishes by active chirality and Schur's lemma. If the physical spectrum instead contains several active simples, radical-triviality must be assumed to apply the even-count argument.

There are two branches at the generic null divisor:

1. **Centrally free quotient.** The [directional theorem](physical-fk-full32-flat-gauge-even-simple-gate-20261129.md) forces an even number of reduced active simples. One is excluded independently of how the old states would be read out.
2. **Nonzero field-quotient torsion.** Its specialization lies in the Euler kernel, because a regular kinetic to the opposite quotient dual kills torsion. In the one-simple case it exhausts the allowed kernel. A regular gauge-descending old-field projection kills it too. Even without such a projection, the [normal crossing test](physical-fk-full32-null-residue-and-boundary-control-20261129.md) gives zero wave residue on every torsion mode, whereas the literal ordinary old action has nondegenerate rank \(128\mid128\). A solution-only identification that preserves the quadratic wave dynamics therefore cannot realize the ordinary target via this torsion route. A representation-only identification is not the same requirement.

This is not an irreducibility theorem, a nonlinear no-go, or a statement about any proposed infinite or nonlocal auxiliary system.

## Independent review, 1 December 2026

**Verdict:** an independent read-only argument audit found no fatal gap in the **ungraded** obstruction as stated above. This is not machine verification, and the review did not certify the four-label parity/center refinement.

- **Flat case:** use a common generic transverse line on which restriction preserves not only the directional cohomology but also the actual kernel-section image and its cokernel. Checking ranks at isolated directions does not establish this. The two intersection lengths for the image sum to twice its generic rank. Opposite Ward duality reverses the free degree, and genuine Lorentz transport identifies the actual kernels at the two signs. Together with the active matrix algebra this gives the even count.
- **Nonflat case:** at the generic smooth null divisor the field-torsion fibre injects into the Euler kernel. If that kernel is one active simple, it exhausts it. Regular gauge-invariant kinetics then give zero normal crossing on it, without assuming an old-field projection. Torsion supported only at the momentum origin is not covered by this wave argument.
- **Scope:** the complexified boost must act on the fields, actual gauge images and kinetic, not merely identify dimensions in two separately chosen charts. For constrained fields, one must also show that the fibre of the proposed field module is the space of admissible fields after specialization. Taking a kernel and specializing need not commute.

**First formalization target:** state and prove the generic restriction lemma for the actual kernel-section image. A comparison of independently stated hypotheses and conclusion is needed before treating a checked lemma as verification of the physical theorem.

## Which assumptions the proof actually uses

| Assumption | Where it enters | Suggested falsification check |
|---|---|---|
| Finite polynomial field and gauge presentation | Finite quotient over the generic null divisor, local freeness in the flat branch, finite directional cohomology on a projective line | Exhibit a legitimate completion or constrained presentation whose actual field quotient is not of this kind, rather than keeping a finite one and changing its notation. |
| Strict charge closure on the gauge quotient | The normal identity \(d(s,y)^2=s\,b(y,y)\), hence a homotopy that kills directional cohomology by the reduced quadric equation | Compute the charge product on arbitrary admissible fields modulo the actual gauge, without setting any Euler component to zero. |
| Genuine polynomial Lorentz covariance | The complex continuation of the real boost transports the whole positive and negative normal charts and equates generic directional ranks | Track the actual gauge image under the continued boost; independently chosen smooth momentum patches do not suffice. |
| Local freeness through the nonzero null shell in the flat branch | Differentiate in a regular field frame, then restrict directional cohomology by general hyperplane cuts | Check actual specialized images, not the value of a readout matrix landing in a larger ambient module. |
| Invariant, formally paired quadratic action | Identify opposite physical quotients as Ward duals; cohomology torsion lengths agree and free degrees are opposite | Verify the \(p\leftrightarrow-p\) formal signs and the actual annihilator of the image at the opposite momentum. |
| One reduced active simple, or radical-triviality for several | The physical directional complex has zero differential; the inclusion image rank is an integer multiple of the active simple dimension | Check the active algebra and the radical action on actual Euler modulo gauge. |
| Ordinary old wave dynamics in the torsion branch | Rules out identifying a zero-crossing torsion kernel with the old physical solutions | Compare normal residues on both parity quotients, not just little-group types or the dimension of a null fibre. |

The flat algebraic step is: directional cohomology on a generic transverse \(\mathbb P^1\) starts with length \(2m\) at both signs; quotienting by the physical space of dimension \(D\) with directional image rank \(r\) leaves length \(2(m-r)\) and free degree \(D-2r\). Ward duality forces the two \(r\)'s to agree and \(D=2r\). Active Clifford divisibility then forces the number of reduced physical simples to be even. The normal crossing step in the torsion branch is separate: a torsion representative \(v(p)\) obeys \(Kv=0\) identically, so \(\dot K v=-K\dot v\) pairs to zero against the opposite kernel.

The algebraic argument is separate from the archive and numerical controls. The literal old charge ranks and opposite-boost transport fix the 11D normalization; the old kinetic payload fixes the actual normal pairing; compact exact examples test particular signs and operations. None is used to extrapolate arbitrary operators from samples. The peer review independently checked generic-line base change, covariance continuation, the active-rank step, Ward duality and the normal crossing argument.

## Positive control: a strict chiral \((2,4)\) polynomial model

Take real \(1+1\) light-cone momenta \(u,v\), with \(q=uv\) up to scale, and a real six-dimensional charge space with bracket matrix
\[
 \kappa_{u,v}=\operatorname{diag}(u,u,v,v,v,v).
\]
Use all exterior fields \(\mathcal S=\Lambda^\bullet C^\vee\), with polynomial charges \(\delta_x=\iota_x+\varepsilon(\kappa(x,-))\) and top Berezin pairing \(B\). Write \(\rho\) for exterior degree in the last four directions. Define a finite free field module \(L\) by keeping all \(\rho<4\) slots and weighting just the \(\rho=4\) slots by \(v\). Its inclusion \(J(p):L\to\mathcal S\) is diagonal with coefficients \(1\) and \(v\).

The strict charge on \(L\) is the restriction in these lattice coordinates. There is no momentum inverse in the resulting maps: contraction from a weighted top slot gains \(v\), and wedge from degree three into a weighted top slot has coefficient one, since the original wedge already carried \(v\). Active arrows preserve radical degree and do not change. Thus \(JQ_L=\delta J\) as a polynomial identity. The Clifford relation follows away from \(v=0\) and then holds polynomially everywhere, without imposing an equation or a gauge relation.

Use the raw fields \(L\oplus(\mathcal S\otimes\det C)\), no gauge, and the quadratic symbol
\[
 K(p)=\begin{pmatrix}0&J(-p)^{\mathsf T}B\\BJ(p)&0\end{pmatrix}.
\]
The tensor factor \(\det C\) compensates the top Berezin density. For a boost with \((u,v)\mapsto(z^2u,z^{-2}v)\), the active charge weight is \(-1\) and the radical charge weight \(+1\); give the weighted top \(L\) slots two extra units and the second exterior field its determinant density of weight \(+2\). Then \(J\), the charges, and the displayed action are covariant. The action is formally paired and invariant because it is the pullback of the off-diagonal Berezin pairing along \((J,1)\), and both maps intertwine. All operators are real polynomial.

For \(v\ne0\) both off-diagonal kinetic maps are invertible, so there are no Euler modes. On the smooth chiral massless branch \(v=0,\ u\ne0\), the kernel is exactly:

- the four active exterior slots in the weighted radical-top degree of \(L\);
- the four active exterior slots in radical degree zero of the companion.

The four radical charges kill these slots exactly. The active algebra has matrix size two, so the eight states give four reduced active simples, of total parity dimensions \(4\mid4\). The transverse derivative in \(v\) pairs the two kernel pieces perfectly, of rank \(4\mid4\). There is a genuine simple wave pole; these modes are not polynomial null generators and are not spectators. The opposite null point is transported by the continued boost in the same polynomial model. The other chiral branch is intentionally not populated by the action, so this is not proposed as a lower-dimensional gravitational theory.

The directional calculation checks the theorem itself. For one copy of the four-radical exterior factor the weighted top inclusion gives the one-step lattice, whose directional cohomology is \(\mathcal O_{\mathcal Q}\) by the normal Clifford-square connecting map. The regular companion has zero directional cohomology. The four active exterior slots therefore give \(m=4\); the weighted top half of the physical space maps onto it, giving \(r=4\). The regular companion half contributes no directional image. Hence \(D=8=2r\) at both signs. The literal isotropic-direction matrix has fibre cohomology dimension eight, while the physical image has rank four; this deliberately distinguishes pointwise cohomology from the directional sheaf computation.

The [exact control receipt](../results/component_euler_action_signature_20261129/full32-even-simple-positive-control-exact.json) checks 1,720,320 squared-charge cells, the boost weights, formal action identities, the simple pole crossing ranks, and the isotropic-direction ranks. The algebraic construction above gives the all-momentum identities. No old 11D gate was replayed for this control.

## Boundary left open

No gap was found by this positive direction-of-implication control. It does not attempt the desired one-simple 11D spectrum. One specific untested mechanism is an **infinite local auxiliary tower with a specified completion and a continuous invariant pairing**. Such a construction would not satisfy the finite-module hypothesis; the directional rank and duality arguments could not be imported without proving the relevant finiteness and base-change properties. To count as off shell, it would need a closed charge action on the completed field quotient modulo actual gauge **before** imposing the Euler equations, followed separately by the old \(128\mid128\) reduced solutions and nondegenerate residues. A tower that closes only after the equations, or an independently inserted null module with zero action residue, would not meet that test. No such new architecture is established here.

The [first specified infinite tower](physical-fk-full32-hilbert-shift-tower-gate-20261129.md) uses a square-summable completion and an actual Hilbert shift. Its strict paired head still gives two physical simples; the bare shift leaves nonshell modes and the dense difference gauge kills every continuous kinetic on its tail. No general infinite-tower obstruction follows.

**Decision before testing another infinite tower.** The [source audit](physical-fk-full32-observable-source-contract-20261129.md) fixes the ordinary currents by the condition that they annihilate actual gauge variations. Their supersymmetry transforms span only a finite-dimensional space at each fixed momentum, even on an infinite tower. No examined formulation specifies which additional continuous probes are physical. Under a full-dual contract, boundedness of every matrix element after subtraction of the prescribed finite-rank pole forces a Fredholm shell kinetic under the stated regularity hypotheses, not an even number of multiplets. A proper probe class instead needs a physical justification, a lift of the old currents, and [observable pole estimates](physical-fk-full32-infinite-propagator-norm-gate-20261129.md) in its stated topology. In either case, check the Euler kernel modulo actual gauge independently. No further shift variants are needed to settle this distinction.
