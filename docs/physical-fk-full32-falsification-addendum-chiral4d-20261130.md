# Falsification addendum: a strict 4D chiral wave model and the exact 11D boundary

30 November 2026.

This addendum retains the scope of the [falsification handoff](physical-fk-full32-falsification-handoff-20261129.md). It adds an independent, standard-sized positive control rather than repeating the six-charge exterior doubling: the complexified free 4D chiral and antichiral multiplet, with a simple physical wave residue. The control verifies a specific limitation of the directional proof: its rank-two directional quadric consists of **two separate points**, so the local length of a physical section at one point need not occur at the other.

## Combined claim and where to try to falsify it

Consider a finite linearized 11D system with regular polynomial field and actual gauge maps, fixed Lorentz covariance, odd charges descending strictly through actual gauge **before** using the equations, and a regular formally paired invariant quadratic kinetic. Require exactly one ordinary \(128\mid128\) active physical simple at nonzero null momentum, with the ordinary nondegenerate normal wave pairing.

| Branch or hypothesis | Exact use in the proof | What would invalidate the implication |
|---|---|---|
| Finite, centrally free field quotient through the smooth null divisor | Permits the normal Clifford differentiation in regular frames and finite directional cohomology | A gauge quotient not locally free must enter the separate torsion case, not the same differential step. |
| Strict descended charges | The normal anticommutator makes the quadric equation act by a homotopy on directional cohomology | The literal old component arrows have an Euler term and are only [chain-homotopy closed](physical-fk-full32-old-equation-complex-boundary-20261130.md) on fields. |
| Irreducible 11D directional quadric and actual generic restriction | A generic transverse line meets two points with the same generic ranks and lengths | Two components, as in the 4D control below, need not have equal localized lengths. Pointwise directional homology is not a substitute for sheaf restriction. |
| Genuine Lorentz transport at both signs | Complex boost continuation identifies opposite directional field cohomology and transports the actual kernels in the graded refinement | Independent opposite charts can have one genuine wave, as in the [one-sided control](physical-fk-full32-one-sided-wave-pair-20261130.md), but not the required Lorentz transport. |
| Formal paired Ward kinetic and radical-trivial physical kernel | Opposite line quotients are dual; free degree reverses, and the relevant active ranks are integral simple multiplicities | Radical-triviality is automatic for a single simple, not for arbitrary multiple kernels. The theorem does not apply to arbitrary radical-nontrivial Euler kernels. |
| Nonzero field torsion, with the ordinary wave requirement | Regular kinetic kills torsion; if it exhausts the one-simple kernel it has zero normal pairing | A representation-only labeling does not reproduce old propagation. Requiring a regular old projection independently kills torsion, but that projection is **not** needed for the zero-wave argument. |

In the flat branch the [graded directional theorem](physical-fk-full32-graded-directional-parity-20261130.md) excludes one simple, in particular in its ordinary parity and center label. In the nonflat branch the torsion fibre injects into the actual Euler kernel, so if that kernel is a single active simple, the torsion fibre exhausts it. Its lift is annihilated identically by the regular kinetic, and differentiation gives zero crossing. This differs from ordinary *equation-cokernel* torsion, for which the connecting map yields the literal nonzero wave residue.

The algebraic proof uses Clifford and Ward identities, generic sheaf restriction, dimensions and normal duality. The historical archive certifies the actual 11D charge ranks, opposite boost orientation, and the ordinary \(128\mid128\) crossing; it does not prove arbitrary cases by numerical sampling. The positive model below is a separate falsification control. No claim about unrestricted formulations or superfield irreducibility follows.

## Independent strict 4D control

Use complexified \(\operatorname{Spin}(1,3)\) with its two rank-two charge spinors and a \(2\times2\) momentum symbol \(p_{a\dot b}\). The four complex charge labels and eight component slots are the complexification of the free chiral system, in chiral and antichiral coordinates. See the [Wess and Zumino chiral multiplet construction](https://cds.cern.ch/record/201649?ln=en) for the historical model; the signs and checks here use the explicitly specified normalization below.

Use two exterior generators on each side. On the chiral fields set
\[
 Q_a=\iota_a,\qquad \bar Q_{\dot b}=\sum_a p_{a\dot b}\varepsilon_a;
\]
on the antichiral fields set
\[
 Q_a=\sum_{\dot b}p_{a\dot b}\bar\varepsilon_{\dot b},\qquad
 \bar Q_{\dot b}=\bar\iota_{\dot b}.
\]
Both close strictly: the only nonzero mixed anticommutators are \(p_{a\dot b}\). There is no gauge and no use of a field equation. Both degree-two slots are genuine auxiliary component fields.

The cross pairing from antichiral fields at \(-p\) to chiral fields at \(p\) is the top exterior coefficient of
\[
 \bar f(\bar\theta)\,f(\theta)\,
 \exp\!\left(-\sum_{a,\dot b}\theta^a p_{a\dot b}\bar\theta^{\dot b}\right).
\]
The exponential truncates after its quadratic term. The opposite block is its formal parity transpose. Both exterior volume measures are invariant under the two determinant-one spin factors, and the contraction with \(p\) is covariant. Berezin integration by parts gives the exact paired Ward identities at opposite \(p\); the checker verifies those identities symbolically for all four entries of \(p\), as well as the full strict charge algebra.

Each cross block has a scalar coefficient \(-\det p\), an auxiliary unit, and a rank-two Weyl symbol at nonnull momentum whose determinant is \(\det p\) up to sign. The full determinant is \((\det p)^4\). Along \(p=\operatorname{diag}(1,s)\), the null kinetic has rank \(2\mid2\) on \(4\mid4\) fields, leaving **\(2\mid2\)** true Euler directions. Its transverse derivative is nondegenerate on those kernels and has rank **\(2\mid2\)**. There are no modes for \(\det p\ne0\), no gauge, and no field torsion. At rank-one momentum the active algebra is \(\operatorname{Mat}_2\), giving two active simples. The two radical charges kill the physical kernel; the physical waves are not spectators.

## Exact reason the directional transfer differs

At the chosen null point, the radical labels are \(Q_2,\bar Q_{\dot2}\). Their normal quadratic form is proportional to \(yz\) for \(yQ_2+z\bar Q_{\dot2}\). In \(\mathbb P^1\), the directional quadric is \([0:1]\cup[1:0]\), not an irreducible quadric. After active extraction, the chiral directional map is \(y\iota_2\) and the antichiral map is \(z\bar\iota_{\dot2}\). Each has an actual sheaf cokernel of length one at its own point and zero at the other. The chiral and antichiral physical vacuum lines map nontrivially to those respective cokernels. This can be checked in the two local uniformizers \(y/z\) and \(z/y\); it is not a count of specialized pointwise homology.

Together the model has total initial directional length two and physical section length two at each momentum sign, consistent with its two physical simples. But the equality of the two intersection contributions **for each individual sector** is false. This checks the precise role of irreducibility without replacing any 11D hypothesis by an analogy. No gap in the stated 11D argument is exposed.

## One untested mechanism outside the finite theorem

A specific remaining option is a genuinely infinite auxiliary tower on the space of sequences \(v_n\) for which every seminorm \(\sum_n e^{2cn}\|v_n\|^2\) is finite, \(c>0\), with a continuous paired action and an explicitly declared physical source class. This is not the earlier square-summable tail and is not a construction here. It would have to prove:

1. Charges and Lorentz transformations act continuously on a common completed domain, and the anticommutator residual of arbitrary admissible fields lies in the **actual** gauge image, without applying \(K\).
2. The completed gauge image and paired kinetic are defined before imposing equations; declaring a dense image to be gauge does not by itself preserve a nonzero pairing.
3. The regular old source and field maps have the ordinary normal residue, and the full Euler kernel modulo actual gauge has no additional modes invisible to the chosen probes.

The last point is independent of an observed pole estimate, as the existing infinite/observable controls show. No such tower meeting these tests has been established, and no large search is proposed until they are specified.

The [exact receipt](../results/component_euler_action_signature_20261129/full32-chiral4d-falsification-exact.json) and [checker](../scripts/fk/seal_component_full32_chiral4d_falsification.py) verify the complete \(8\)-slot polynomial model and its rank-one momentum crossing symbolically, and bind the 11D theorem and old boundary receipts without replaying them.
