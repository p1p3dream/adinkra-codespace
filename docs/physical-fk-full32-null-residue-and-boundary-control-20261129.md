# Null torsion has zero wave residue, unlike the ordinary 11D equations

29 November 2026.

A solution-only relabeling can evade the regular old-projection assumption of the [flat gauge theorem](physical-fk-full32-flat-gauge-even-simple-gate-20261129.md), but the proposed torsion modes then have a further exact defect: the quadratic action gives them zero normal wave pairing. The authenticated ordinary 11D equations have a nondegenerate normal pairing of rank \(128\mid128\). Thus a torsion-only kernel cannot reproduce the ordinary wave dynamics by an identification that preserves this pairing, even if the identification is defined only on solutions. The usual on-shell component theory supplies a concrete boundary control: it retains the old action and modes but fails strict supersymmetry closure **before** imposing the equations.

## The pairing measured here

Let \(K(p)\) be the formally paired kinetic on finite raw fields, with actual polynomial gauge columns \(G(p)\) and \(K(p)G(p)=0\). At opposite nonzero null momenta the normal crossing form on Euler solutions is, up to the choice of a nonzero normal coordinate,
\[
 {\cal B}(u_-,u_+)=u_-^{\mathsf T}\dot K(p_*)u_+.
\]
The dot is the derivative on a curve transverse to \(q=0\) at \(p_*\). The left vector is an Euler solution at \(-p_*\); formal symmetry, with the usual sector sign, makes it a left null vector of \(K(p_*)\). This form is well defined modulo actual gauge. Differentiating \(K G=0\) kills any right gauge element against a left null vector; the left version is the formally paired identity.

The form measures simple normal elementary factors of the equation symbol after actual gauge. On a free quotient over the normal local ring, split off the invertible minor of the kinetic with regular row and column operations. The residual begins at first order in a normal uniformizer. Its first coefficient is exactly the crossing form on kernel and left kernel, since derivatives of the frame and of the unit eliminations vanish against the two null vectors. If this coefficient is nondegenerate, the residual has only simple normal factors; its inverse has simple mass-shell poles with nonzero residue. This is an intrinsic symbol test for quadratic wave dynamics and does not require choosing an inverse in the polynomial gauge or field maps.

## Torsion field classes give an identically zero crossing form

At the generic normal divisor, let \(M=X/\operatorname{im}G\) be the actual raw field quotient, and let \(t\in T\) be central torsion in \(M\). Lift it to a regular raw column \(v(p)\) in the normal local ring. Some \(q^k v\) is in the actual gauge image, so
\[
 q^k K v=0\quad\Longrightarrow\quad K v=0
\]
over the local ring: the raw target is torsion free. After clearing unit denominators if needed, this is a regular polynomial Noether direction, not a new zero of \(K\) appearing only at mass shell. Differentiating this identity gives
\[
 \dot K(p_*)v(p_*)=-K(p_*)\dot v(p_*).
\]
The crossing form with \(v(p_*)\) consequently vanishes against **every** left Euler solution. The other slot obeys the opposite-momentum version. This remains true if the actual gauge list does not include the regular Noether column \(v\).

There are two immediate consequences in the one-simple case. If torsion of the field quotient supplies the entire physical kernel, as it must if it is nonzero and the total null kernel is \(128\mid128\), the whole crossing form is zero. Also the induced kinetic on the centrally free part of \(M\) is nonsingular at the divisor, since no further Euler modes are allowed. Regular gauge-invariant source functionals annihilate \(T\), and the inverse on the free quotient has no mass-shell pole there. Thus a merely isomorphic null representation in \(T\) does not have the ordinary quadratic wave residue. If the actual gauge is assumed complete with respect to regular polynomial Noether directions at the divisor, the lifts \(v\) are already gauge and there is no field-quotient torsion to begin with. Completeness is a separate hypothesis, not a relabeling of a stated gauge image.

## Exact old-component comparison

Take the literal normalized old component action at \(p_*=e_0+e_1\) and the transverse curve \(p(s)=(1+s)e_0+e_1\), whose \(q\) is \(-2s-s^2\). Write the archived bosonic coefficient at a commuting momentum pair as \(K_{ij}\); then \(\dot K_B=2K_{00}+K_{01}\) and the odd derivative is the archived Rarita coefficient \(E_0\). The replay works over the rationals in both raw parity spaces. A uniform nonzero normalization is applied to the even action after restoring its relative metric and three-form scale; this does not change any crossing rank.

| Old sector | Raw null kinetic kernel | Actual gauge rank | Normal crossing rank | Crossing radical dimension |
|---|---:|---:|---:|---:|
| Even metric and three-form | 184 | 56 | **128** | 56 |
| Odd vector-spinor | 160 | 32 | **128** | 32 |

Derivative gauge identities show the actual gauge image lies in the crossing radical, so the rank equalities prove that the physical pairing is nondegenerate. The control that differentiates in the **tangent scaling** direction instead gives zero in both sectors, distinguishing the real transverse test from an arbitrary momentum derivative. The ordinary momentum-normal factors on the two free old gauge quotients therefore have multiplicity 128 in each parity and order exactly one. The associated simple wave residues cannot equal the zero form from a torsion-only gauge quotient.

This conclusion also applies without assuming a regular inverse projection onto old fields if one demands a regular, action-preserving embedding \(I\) that carries old null solutions to the new Euler kernel. For \(K_{\rm old}(p)=I(-p)^{\mathsf T}K_{\rm new}(p)I(p)\), differentiation and left/right nullness remove both terms containing \(\dot I\). The crossing form on those solutions is the pullback of the new one. Old rank \(128\mid128\) cannot be obtained from zero. Likewise an identification defined only on solutions cannot be action-equivalent if it is required to preserve the normal pairing or the propagating pole. A solution-only identification that throws away these dynamical data is not excluded by the crossing identity as a statement about representation spaces.

## Concrete boundary control: the literal on-shell component system

Keep just the authenticated old fields, ordinary gauges, kinetic and linear supersymmetry transformations. Impose the ordinary Euler equations before claiming strict closure. The literal homotopies give the bosonic commutator defect as gauge and the fermionic commutator defect as gauge plus the actual Euler term. On the solution quotient that Euler term vanishes. The ordinary Weyl, four-form and gravitino curvatures remain the physical observables, with the ordinary \(44+84\mid128\) modes and the nondegenerate crossing pairing above. No state or topological spectator has been appended.

This control fails exactly the crucial strict-off-shell hypothesis: on the momentum-polynomial field quotient by ordinary gauge alone, the old fermionic anticommutator at \(a=b=0,p=e_0\) has the literal transverse residual \(-2\) at slot 33. Imposing the equations to remove that term gives on-shell, not off-shell, supersymmetry. Nor does imposing the polynomial kernel globally manufacture a new regular field module whose fibre provides those states: the full-ring old kinetic kernel is precisely the ordinary gauge image, while the physical Euler kernel appears after taking the null fibre. In a local free old gauge quotient its normal connecting classes are the Tor of the **equation cokernel** of \(K_{\rm old}\). They are not torsion in the **field quotient**. This distinction accounts for their nonzero normal residues.

The boundary check therefore supplies a working on-shell control and rejects the torsion-only escape if physical equivalence includes the old quadratic dynamics. It does not exhibit a new constrained off-shell formulation. A formulation in which the universal finite polynomial strictly closing gauge quotient or invariant quadratic pairing is absent would require a separate analysis.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-null-crossing-residue-exact.json) binds the old kinetic payload and exact kernel and crossing ranks. A compact symbolic control varies a polynomial Noether generator with momentum and verifies both its zero crossing and a separate genuine simple-pole crossing. The torsion argument itself is the differentiated algebraic identity above.
