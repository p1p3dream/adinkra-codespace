# A constant auxiliary radical cannot rescue unconstrained algebraic elimination

29 November 2026. This extends the [kinetic-mixing corollary](physical-fk-kinetic-mixing-witt-corollary-20261129.md) only for momentum-independent auxiliary Hessians.

## Statement

Allow a singular constant symmetric even Hessian and a singular constant skew odd Hessian, with arbitrary polynomial mixed kinetics. Keep the original ordinary gauge on the old fields, finite real free auxiliary modules, action invariance, and strict polynomial full-32 closure on the gauge quotient. Require the auxiliary linear stationarity equations to be solvable for **every** old-field configuration without using old equations of motion or constraining old fields, and to yield the exact authenticated old quadratic action in the old coordinates. Under these assumptions there is no completion. The old supersymmetry blocks need not equal the archived blocks.

## 1. Constant radicals decouple if elimination is unconstrained

In each parity let \(H\) be the auxiliary Hessian, \(J=\ker H\), and \(C\) the old-to-auxiliary-dual mixed kinetic block. The auxiliary equation is \(H a+C o=0\). For every \(j\in J\), this implies \(j^{\mathsf T}C o=0\), since the left radical of a symmetric or skew form equals its right radical. If this equation is to be solvable for arbitrary \(o\), it forces \(j^{\mathsf T}C=0\) as a polynomial identity. By formal adjointness there is also no opposite mixed block on \(J\).

Choose a constant vector-space complement \(P\) to \(J\). The restriction of \(H\) to \(P\) is invertible. Complete the square on \(P\) with the parity signs in the kinetic-mixing corollary. This preserves the actual old gauge because \(CG_{\rm old}=0\). The new kinetic is the direct sum of the authenticated old action, the invertible constant form on \(P\), and zero on \(J\). This reduction does not apply to a radical multiplier for which \(j^{\mathsf T}C o=0\) imposes a genuine constraint on old fields.

## 2. The old polynomial kinetic kernels are the actual old gauges

Let \(R=\mathbb R[p_0,\ldots,p_{10}]\) and let \(k\) be its fraction field. The exact polynomial Noether identities \(K_B G_B=0\) and \(E G_\psi=0\) and the kinetic and gauge ranks at \(p=e_0\) show that the kernels over \(k\) are exactly the corresponding gauge images. Indeed the respective lower bounds on kinetic ranks (175 and 320) and gauge ranks (56 and 32) already sum to the full field counts. Passing to \(k\) alone would not prove equality over \(R\). Here the actual gauge images are saturated:

- **Vector-spinor:** If \(p_i \epsilon\) is polynomial for every \(i\), then \(\epsilon\) is polynomial: a denominator at any irreducible polynomial is excluded by some \(p_i\) that is a unit at that prime.
- **Symmetric gradient:** Suppose \(p_i v_j+p_j v_i\) is polynomial with rational \(v_i\). At each irreducible prime \(d\), choose \(j\) with unit \(p_j\) there. The diagonal \(2p_jv_j\) makes \(v_j\) regular there; the off-diagonal \(p_i v_j+p_jv_i\) then makes every \(v_i\) regular there. A rational function in this polynomial ring that is regular at every irreducible prime is polynomial.
- **Three-form:** For the exterior gauge \(p\wedge\), any rational gauge image that is polynomial is killed by \(p\wedge\). In exterior degrees \(k<n\) for \(n\) polynomial variables, such a polynomial \(k\)-form is in the polynomial image of \(p\wedge\). To see this inductively, write \(p=p'+p_n e_n\) and the closed form as \(a+e_n\wedge b\). Then \(p_n a=p'\wedge b\). Reducing modulo \(p_n\) and applying the lower-dimensional statement in degree \(k-1<n-1\) gives \(b=p'\wedge c+p_n d\). It follows that \(a=p'\wedge d\) and the form equals \(p\wedge(d-e_n\wedge c)\). In degree zero the wedge map has zero kernel; this starts the induction.

The resulting equality is an equality of off-shell polynomial Noether directions. It is not the kernel of the action specialized to a null momentum, the module of physical solutions, or a quotient by the field equations. The [literal input checker](../scripts/fk/seal_component_kinetic_polynomial_kernel.py) replays 4,360,356 bosonic and 743,424 fermionic polynomial Noether coefficients, verifies the nonzero rank minors, and detects a wrong exterior gauge sign in 32 cells. The [receipt](../results/component_euler_action_signature_20261129/polynomial-kinetic-kernel-inputs-exact.json) supports the coefficient and rank claims; the saturation argument is symbolic.

## 3. Closure descends to the already excluded class

After the shear, the full polynomial kinetic kernel is exactly
\[
 \operatorname{im}G_{\rm old}\oplus J.
\]
Action invariance maps this kernel into itself in both parities. For example, if the odd kinetic kills \(v\), the adjoint identity forces the even kinetic to kill its fermion-to-boson image. The reverse statement follows by the formal adjoint. Strict closure modulo ordinary gauge therefore descends to the quotient by the full kinetic kernel, regardless of whether \(J\) was originally declared a gauge. Deleting the constant split summand \(J\) leaves free auxiliary field modules \(P\) and precisely the original gauge on the old fields. Explicitly, with inclusion \(i\) and projection \(\pi\) for the retained fields, take \(\widetilde Q_a=\pi Q_a i\). The difference between the new anticommutator and \(\pi\{Q_a,Q_b\}i\) factors through \(\pi Q_a(J)\) or \(\pi Q_b(J)\) because \(1-i\pi\) projects to \(J\). These terms lie in the old gauge. The reduced action is invariant and the strict full-32 relation holds, so the kinetic-mixing corollary gives the contradiction.

The reduction and the saturation argument were independently reviewed under the stated solvability and effective-action hypotheses.

The argument does not exclude a momentum-dependent Hessian singular at the origin, an origin-singular auxiliary gauge complex with an actual derivative gauge quotient, or auxiliary multipliers that genuinely change the old off-shell field domain. It does not address irreducibility or the independent frozen physical F/K calculation.
