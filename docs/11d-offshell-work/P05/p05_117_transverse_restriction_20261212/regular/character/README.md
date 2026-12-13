# Eleven-dimensional supersymmetry: a submodule is not a quotient

**Question.** Can we keep the physical massless multiplet in a smaller representation of all 32 supercharges? In one explicit family the answer depends on what “smaller” means. Taking a quotient reduces the required component count by a factor of 128 compared with taking a submodule, but the smallest quotient loses regular transverse rotation symmetry.

## Physical reference and scope

For a nonzero null momentum the compact rotation group is Spin(9). The standard linearized 11D supergravity polarizations are the graviton (44), three-form (84), and gravitino (128): 128 bosonic and 128 fermionic states. See [the light-cone count, section 3](https://arxiv.org/pdf/hep-th/0509137#page=31). Those 256 states are what we require a reduction to retain. They are not a count of auxiliary fields.

We study one [gauge-reduced carrier](../../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md) selected by the eigenvalue 117 of four times the quadratic Casimir, not every representation with that eigenvalue. Vary momentum in one prescribed family transverse to the light cone. Write δ for the normal coordinate, R = ℚ[[δ]], K = Frac(R). The field and equation spaces are free R-modules with a map D between them, invertible over K. At δ = 0 the kernel of the specialized map gives the waves. This is **not** a specialization at zero momentum.

A submodule means choosing a generic charge-invariant field subspace, taking its image by D over K and intersecting both spaces with the original R-modules. A quotient means dividing both terms by such a pair. We do not invert δ on the light cone. In particular, removing a pair whose differential is invertible over R preserves the special kernel and cokernel, even if there is no equivariant complement.

## Results on this family

| Object | Generic rank of each term | What is irreducible? |
|---|---:|---|
| [Original selected carrier](../ambient/README.md) | 73,400,320 | Joint action of the supercharges and the full connected generic little group over K. Reducible for the charges and just transverse Spin(9). |
| [Smallest embedded pair retaining a wave](../../README.md) | 8,388,608 | Joint action of the charges and transverse Spin(9) on this particular pair. For charges alone it is 128 copies, not simple. |
| [Explicit quotient of the smaller pair](../quotient/README.md) | 65,536 | Generic charges alone. All 256 waves survive, but regular compatible transverse Spin(9) is obstructed under the stated hypotheses. |

The [lower bound](../ambient/README.md) on embedded pairs requires **no rotation assumption on the submodule**. One generic charge simple has rank 2¹⁶. The wave forces at least 128 copies because the first allowed surviving tensor pairs a 128-dimensional charge factor nondegenerately with its multiplicity space. The [character check](COUNT.md) explains the dimension behind that step. A quotient need not embed back into the original space, so it does not contradict the bound.

The full generic little group here is not the massless Spin(9). Over a splitting field the generic rotation algebra is of type D5 and the parent separates into two conjugate pieces. The joint irreducibility statement is over K. A [stronger size result](../covariance/README.md) requires retaining a particular spinor-stabilizing Spin(7), regular transverse rotations and a full generic little-algebra extension. It does not decide arbitrary replacement rotations.

## Question for Jim Gates

**What would make elimination by quotient physically admissible in an off-shell construction?** In particular, if the discarded field/equation pair is invertible along this momentum family and the quotient preserves all polarizations, what further test would establish that it is a local Lorentz-covariant elimination of auxiliary fields rather than just a momentum-dependent reduction?

The smallest quotient already fails the regular Spin(9) test. The question is what to require of a viable reduction, not whether that quotient is a finished multiplet. No result here establishes a local strictly closing 11D theory or a global action.
