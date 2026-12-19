# An origin-singular 3/7-form BF auxiliary pair: first coupling test

29 November 2026. A concrete changed auxiliary module, not a completion.

## Polynomial presentation

Over \(R=\mathbb R[p_0,\ldots,p_{10}]\), introduce two real bosonic fields \(b\in R\otimes\Lambda^3 V^*\) and \(c\in R\otimes\Lambda^7 V^*\) and no new fermions in this specific sector. Keep the ordinary old fields and ordinary gauge fixed. Give the new fields independent polynomial gauges
\[
 b\mapsto b+p\wedge\beta_2,\qquad c\mapsto c+p\wedge\gamma_6.
\]
Each gauge parameter has a reducibility map \(p\wedge\) from the next lower exterior degree, continuing down to scalars. There are no extra algebraic constraints. The gauge parameters and reducibility parameters are not field components.

Choose a fixed volume form and define the \(165\)-by-\(330\) cross block \(D(p)\) by
\[
 b^{\mathsf T}D(p)c=\bigl(b\wedge p\wedge c\bigr)/\mathrm{vol}.
\]
The even auxiliary Hessian is \(H(p)=\left(\begin{smallmatrix}0&D(p)\\-D(p)^{\mathsf T}&0\end{smallmatrix}\right)\), which is formally self-adjoint for \(T^\dagger(p)=T(-p)^{\mathsf T}\). This is the quadratic BF action, with no old/new kinetic mixing in this test. Both Noether identities and consecutive gauge-reducibility compositions follow from \(p\wedge p=0\).

This changes the hypothesis of the algebraic no-go: both the kinetic and all gauge arrows vanish at \(p=0\), and the nonzero-momentum gauge quotient cannot be extended to the origin as a quotient by constant shifts. There is no free constant nondegenerate auxiliary Hessian to split off here.

## No added local propagating modes, including at null momentum

For any fixed \(p\ne0\), choose a complement \(W\) to the line \(\mathbb R p\) in \(V^*\). The gauge quotient of the two fields is \(\Lambda^3 W\oplus\Lambda^7 W\). The Hessian pairs these two spaces perfectly by the 10-dimensional wedge pairing. Each has dimension 120, so the quotient kinetic rank is 240 and the Euler kernel modulo gauge is zero. No metric, \(p^2\), or timelike assumption is needed. In particular, the result holds for every nonzero null covector. This is a pointwise field-symbol test and not a claim that global BF zero modes vanish. At \(p=0\) the specialized kinetic and gauge images are zero.

The [exact checker](../scripts/fk/seal_component_bf_3_7_first_gate.py) checks 6,229,080 integer Noether coefficients, both coordinate gauge supports, and exact rank minors at representative timelike and null momenta. A wrong BF sign is detected. [Receipt](../results/component_euler_action_signature_20261129/bf-3-7-first-gate-exact.json).

## First old-Euler coupling: a scoped obstruction

Keep the fixed archived old supersymmetry blocks, the authenticated effective old action, separate BF kinetics and the independent old and BF gauges. Let \(L_a\) be the map from the BF pair into the old gravitino and \(M_a\) its partner from the old gravitino into the BF pair. Both are regular polynomial maps. The first old-fermion OO correction this sector could provide is \(L_aM_b+L_bM_a\).

For a basis \(r\)-form \(u\) of either BF parity-even field, every axis \(i\) in its support makes \(u\) an auxiliary gauge image at \(p=t e_i\) for \(t\ne0\). Gauge preservation puts \(L_a(t e_i)u\) in the actual old spinor gauge slot \(i\). Project onto the complement of that slot and then take the constant coefficient in \(t\). Therefore \(L_a(0)u\) lies in slot \(i\) for each axis in the support of \(u\). Every such support has at least two axes and old spinor gauge slots are disjoint. Thus \(L_a(0)=0\).

The off-diagonal action identity is \(H M_a=-L_a^\dagger E\). Taking degree one yields \(H(p)M_a(0)=0\), because \(L_a(0)=0\) and \(E\) is degree one. The intersection of all \(\ker H(e_i)\) is zero: each is the BF gauge subspace supported on form coordinates containing \(i\), and no basis form of degree 3 or 7 contains all 11 axes. Hence \(M_a(0)=0\) as well. The whole BF contribution to old-fermion OO starts at degree two. It cannot cancel the actual degree-one Euler class, witnessed by the archived \(-2\) cell at charge pair \((0,0)\), \(p=e_0\), input and output 33 outside the spinor gauge slot.

By itself this pair also fails total parity equality at \(e_0\): \(175+240=415\) even quotient directions versus 320 odd. The derivative-order result gives a separate restriction: adding other decoupled spectator fields cannot make **this BF insertion** supply the required Euler correction. An independent new sector that supplies its own correction is not excluded by this statement. No auxiliary equations of motion were used in the off-shell obstruction.

This closes the stated block-diagonal 3/7-form BF bridge with frozen old arrows. It does not rule out all origin-singular gauge complexes, changes of mixing or gauge compatibility, or the independent frozen physical F/K calculation.

The same support proof applies to every paired exterior degree \(r/(10-r)\) with \(2\le r\le8\). It also applies with a fixed finite real carrier on one factor and the dual carrier on the other, since taking the constant coefficient and intersecting the actual coordinate gauge slots commutes with a fixed tensor factor. No further individual high-form BF tests are needed in this category. The [1/9-form pair](physical-fk-gauged-bf-1-9-coupling-20261129.md) lies outside this vanishing rule.
