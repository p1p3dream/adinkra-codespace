# Where the unrestricted origin scale survives the uncurled equations

20 November 2026. The previously verified unrestricted origin operator fails the first uncurled metric law on square-zero momenta. On a specific **length-24 cubic quotient**, however, a pure-scale operator survives the uncurled metric and reverse gravitino laws, ordinary Euler, the unchanged matter descendant, and the actual scalar-preserving source gauge. Its literal four-form coefficient is nonzero on the operator, not only a chosen input. Both examples use an odd scalar multiplier, outside a parity-preserving covariant scale ansatz.

## Square-zero bounds

The fixed 77 frame columns are of momentum order at least two, so they vanish on every module killed by \(\mathfrak m^2\). In the remaining scale, the literal orders at \(p=0\) are zero for the conformal metric, two for the three-form, and three for the strict gravitino. This follows from the exact scale coefficient plan and constant Clifford projection. Charge contractions always add a momentum.

The first uncurled condition is \(D_\alpha h+\kappa B_\alpha(\psi)\in\operatorname{im}(p\odot-)\). Reduce it modulo \(\mathfrak m\) on the coefficient module. Every metric gradient reduces to zero. If the reduced scale is nonzero, let \(d\) be its lowest exterior degree. At exterior degree \(d+1\) only the metric derivative can occur, since the strict gravitino adds three charges. Thus all exterior insertions kill the degree-\(d\) scale. The identity \(\sum_a\iota_a(D_a\wedge -)=(32-d)I\) forces \(d=32\). At square-zero momentum, all ordinary matter curls of a reduced top-exterior scale vanish: the leading exterior product is too large, and a contraction produces a second momentum. This argument needs no covariance or parity restriction.

The previous [square-zero witness](physical-fk-frozen-pure-scale-origin-operator-20261120.md) gives an exact failure in the first uncurled law: acting by \(D_0\) on its scale in spinor row 2 gives nonzero degree-31 mask **0xfffffffd** at \(p=0\), before the constant conformal factor. Neither the metric gradient nor the cubic strict gravitino term can cancel it.

There is also a curvature-only square-zero exclusion under covariance. A polynomial equivariant scale row from a spinor source to a scalar has odd PBW parity by the spin centre. Its matter Euler and descendant residuals at first order are linear in the effective momentum covector \(n\). At a nonnull \(n\), the Rarita Euler row kills every closed Rarita curl, and the descendant makes all \(D_\alpha G_4\) vanish. Exterior insertion forces \(G_4\) to have degree 32, incompatible with the odd PBW parity. This implies the same result for a null effective direction: the orbit of a nonzero null covector spans the degree-one vector representation. More generally, with a space \(U\) of invariant constant scale symbols, the universal first-order residual is equivariant on \(V^*\otimes U\), with \(U\) trivial. Its kernel is \(V^*\otimes U_0\) by semisimplicity and vector irreducibility, and the curvature vanishes on that kernel by the nonnull test. These linear maps remain exact after tensoring with the coefficient vector space.

For **pure scale** the uncurled exclusion extends to all uniform jets \(S/\mathfrak m^N\) with Einstein imposed. The conformal Einstein row first forces \(\mathfrak m^2s=0\), so \(s\) has momentum bands \(N-2,N-1\). Only the \(N-2\) band enters a matter curl. In the uncurled metric equation at that band, normal-order contractions cannot contribute. The lowest-degree metric derivative is a conformal polynomial gradient, since the uniform truncation imposes no relation in that band. Such a metric is zero by evaluating a nonisotropic transverse diagonal at generic momentum. The same exterior argument makes the band top exterior, so its matter curls vanish. This higher-uniform-jet statement is pure-scale only.

## A cubic origin quotient with a genuine uncurled operator

Let \(B\) have graded basis \(1,p_i,v_i,u\) of degrees \(0,1,2,3\). Its nonzero positive-degree products are
\[
 p_i p_j=\sum_k c_{ijk}v_k,\qquad p_i v_j=\delta_{ij}u ,
\]
with \(c_{000}=c_{0ii}=1\) for \(1\leq i\leq10\), including symmetric permutations, and all other coefficients zero. This is a quotient of the central momentum ring. In particular \(p_i^2=v_0\) for all \(i\), \(p_0p_i=v_i\) for \(i>0\), and \(\mathfrak m^4=0\). The replay checks every associativity triple.

Use zero frame and the literal independent scale
\[
                s=v_0 T L,\qquad L(\Phi)=\sum_aD_a\Phi_a ,
\]
where \(T\) is the previous degree-29 word with mask **0xfffffff8** (or any linear combination of degree-29 words). Because \(p_i v_0=\delta_{i0}u\), the four-form top coefficient table is exactly the prior nonnull chart table with \(t\) replaced by \(u\). Normal-order contractions introduce an extra momentum, so they do not enter that table. In particular,
\[
 (G_4)_{0123}\big|_{\Phi_2}=-15840\, i\,u\,D_{\rm top}.
\]
The whole degree-29 family has **exact rank 3,840** in this four-form operator image. This is a coefficient-space rank, not a number of physical states.

The metric is an ordinary gradient, not just curvature-flat: for the conformal factor \(\eta v_0 T L\) take vector parameter \((-p_0,p_1,\ldots,p_{10})T L/2\), multiplied by the same constant as the literal conformal readout. The diagonal uses \(p_i^2=v_0\); an off-diagonal \(0i\) term cancels, and other off-diagonal products are zero. The strict gravitino has no degree-two momentum part, as its exterior order there would be \(30+3=33\). All remaining gravitino coefficients are in the cubic socle \(ku\). Every spinor one-form in that socle is an actual gradient by \(p_i v_j=\delta_{ij}u\). Thus \(R_\psi=\mathsf R=0\).

- The first uncurled metric law holds: \(D h\) and the metric response of the gravitino gradient are both metric gradients.
- The reverse uncurled gravitino law holds: the connection of a metric gradient and \(D\psi\) are gradients, and every flux term is in the socle, so is also a gradient.
- The uncurled three-form relation modulo actual exterior gauge holds. In degree two the three-form is top exterior, so its derivative contributes only in the cubic socle. The \(W^2\psi\) term is likewise in the socle; every such three-form is an exterior gradient by the same dual pairing.
- Einstein and Rarita vanish; Maxwell and the unchanged curled descendant hold since every momentum and every charge kills the socle top-exterior four-form. The source gauge condition follows from \(L G_2=L G_5=0\), not from replacing gauges by curvature kernels.

These are identities on all source inputs. Ordinary target gauge cannot remove the nonzero curl. This example uses a nonuniform origin quotient and an unrestricted odd scalar multiplier. It does not give a regular physical off-shell \(F\), the missing \(K\), or curvature surviving at nonzero momentum.

[Boundary replay](../scripts/fk/seal_corrected_77_origin_scale_boundaries.py), [cubic operator replay](../scripts/fk/verify_frozen_uncurled_cubic_scale_operator.py), and [operator receipt](../results/fk_eq40_20261031/physical-fk-frozen-uncurled-cubic-scale-operator-20261120/sealed.json).

The [cubic conformal-profile classification](physical-fk-frozen-cubic-conformal-profile-20261120.md) proves that a pure-scale curvature operator passing Einstein and the first uncurled law on a full-catalecticant cubic quotient requires one explicit nonnull cubic family. The unrestricted odd witness realizes this family. A homogeneous parity-preserving pure scale gives no curvature even there.

The [mixed uniform-origin theorem](physical-fk-corrected-77-uniform-origin-20261120.md) excludes all ordinary curvature on every \(S/\mathfrak m^N\) for the full fixed corrected 77 frame family and an arbitrary independent scale. It needs Euler, the unchanged descendant and the first uncurled metric law, but not source descent, the reverse relation or PBW parity. It does not identify curvature-flat nongauge potentials or cover mixed nonuniform origin modules.
