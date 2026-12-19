# Can the 11D unconstrained scalar be reduced by a free covariant quotient?

**No proper nonzero quotient in the category specified below.** This is a result about the full 2³²-component scalar, not an assertion that it gives the equations of supergravity. At generic non-null momentum it is highly reducible. The obstruction is to retaining all 32 supercharges and spacetime covariance in a literal quotient that is locally free at zero momentum.

There is also an exact [order-eight obstruction](POLE.md) to splitting out its 117 sector at the null divisor, even without covariance of the splitting. This is a different calculation from the [matched field quotient](../free_quotient/README.md) and the [pure-spinor parent](../strict_parent/README.md).

## Category and connection to the scalar scan

Take the unconstrained scalar V of [Gates, Hu and Mak, especially §4](https://arxiv.org/pdf/2002.08502#page=37), at linear order. Work over the eleven momentum polynomials localized at the origin, in characteristic zero. Complexify to test necessary conditions. Use algebraic Spin(11) covariance (the complexified Lorentz action), regular through the origin. Over the local ring this may equivalently be tested on equivariant germs with the usual torus weight decomposition on the fixed rest line. Assume a surjective even momentum-linear map of finite modules V → F intertwining the 32 geometric charges and rotations, with F free at the vertex. Here momentum-linear means linear over the momentum ring, not a bound on derivative order. Gauge transformations may constitute the kernel; it need not be a direct summand under supersymmetry. We do not assume an invariant metric, kinetic matrix, signed-permutation basis or equations of motion.

This is simplicity in the **exact category of covariant finite free terms with strict charges**: admissible subobjects have free quotient. It is **not** simplicity against arbitrary invariant submodules. In particular, saturation gives a torsion-free quotient, not necessarily a free one. A free module of raw potentials with a nonfree gauge quotient is not covered. Neither is a subquotient formed only after first imposing nonsplit constraints.

## What 117 means in this scalar

At a generic non-null momentum, let H=Spin(10) and denote its two half-spinors by L and L*. On the 32 θ coordinates the scalar has charges ∂ + B(p)θ with anticommutator 2B. Acting on the top θ form by ordered distinct charge words gives a triangular basis with unit leading contraction coefficients. This identifies V with the left regular Clifford module, with the natural H action by algebra automorphisms since the top form is invariant. At non-null p it is End(S), where S = Λ L has dimension 2¹⁶ (the determinant twist is trivial). The spin implementer on the **left** accounts for the action on charges. The commuting multiplicity representation is S*, with the same total character as S. Every joint subquotient has character S ⊗ N for a subrepresentation N of S*, by matrix units and complete reducibility. This is an ungraded necessary test, so a graded solution cannot escape it.

In doubled orthogonal weights the label is w·(w+2ρ), with doubled ρ=(8,6,4,2,0). The raw scalar contains precisely one pair of label 117, of weights (3,3,1,1,±1), each dimension 560, in right Fock degrees 3 and 13. Its total rank is 73,400,320. This matches the generic geometric joint representation of [single117](../../../p05_full32_standalone_117_irreducible_wave_carrier-20261205.md) after forgetting the marks and grading. It is not a native change of basis, a match of integral lattices or a wave detector. **Right Fock degrees are not θ levels.** In particular 117 is not the label of the Lorentz 65 at θ level 16.

## A short pencil-and-paper exclusion for 117 by itself

A regular free covariant field list has a Spin(11) representation at zero. On a fixed non-null line Spin(10) acts on the fibres and not on the parameter. Its torus weight spaces have constant ranks from the generic point to zero: the term is free, and the weight summands are direct summands. Thus the generic character must restrict from an actual Spin(11) character.

For 117 alone the largest first doubled weight of S ⊗ N is 8+3=11. The first-coordinate-8 space in S comes from taking all eight positive-first-coordinate modes and no negative modes; it is one-dimensional. The first-coordinate-3 space in N is Λ³ of each of the two eight-dimensional Spin(8) half-spinors, by taking three positive modes in Λ³ L and its dual. These are the two 56s, of doubled highest weights (3,1,1,±1), by triality or direct weight addition. No 8 is present.

At the first-coordinate maximum a Spin(11) lift would have a Spin(9) action on that slice, restricting to this Spin(8). The Spin(9) and Spin(8) here are the residual groups for a weight coordinate, not a change of the physical momentum to null. By orthogonal interlacing a Spin(9) constituent accounting for a highest 56 would also have to contain an 8: its highest weight must be (3,1,1,1) since its own truncated highest weight occurs. It branches to both 56s and both 8s. Equivalently the virtual Spin(11) lift requires coefficient −1 at (11,1,1,1,1). Hence **no free covariant field term of just this generic type**, even in an alternative lattice. Extra generic types can change this test.

## Why no proper free quotient of this one scalar exists

If F is free, the kernel of V → F is free over the local ring: split the surjection as modules only. The kernel inherits regular covariance and all charges. Therefore the generic quotient inventory N and its complementary inventory in S* must **both** pass the restriction test. There is no assumption of a supersymmetric splitting.

The Spin(11) and Spin(10) tori have equal rank. The larger Weyl group permits an odd coordinate sign flip. Since S is invariant under this flip, the Laurent character ring has no zero divisors, and the product S ⊗ N must be invariant, the two conjugate multiplicities in N must agree. This is also true for the kernel. Counting the actual right oscillator gives 15 packages with four capacities of two and eleven of one. Every possible inventory occurs among 3⁴·2¹¹ = 165888 vectors. Repeated copies count as multiplicities, not discrete choices of subspaces.

| Condition | Number of character inventories |
|---|---:|
| After conjugate matching | 165888 |
| Quotient alone is an actual Spin(11) character, including zero | 659 |
| Of these, containing 117 | 285 |
| Quotient and kernel both actual | **2** |

The last two are the empty and full inventories. Free rank zero forces the corresponding term to vanish, completing the exact-category decision. See [direct calculation](bridge.log) and [independent inverse branching](audit.log).

As a secondary comparison, the full ungraded scalar has multiplicities (1,18,2) for the Lorentz (65,165,320). Requiring all three somewhere in a one-sided character leaves 388 inventories, 158 with 117. This does not impose the paper's θ-level conditions and is not a physical counting rule. The two-sided test uses none of these marks.

## Boundary

A smaller candidate must relax at least one premise, for example by retaining a nonfree gauge quotient, using a constrained source, or changing the parent. This proof does not supply a local field theory, prove ordinary 11D off-shell irreducibility, or turn the [generic Garden control](../../garden/README.md) into native transformation laws. The 256 nonzero-null states, 583 ordinary vertex cohomology dimension, 329273 matched-image defect and ordinary +2 versus raw −4 conventions are unchanged.
