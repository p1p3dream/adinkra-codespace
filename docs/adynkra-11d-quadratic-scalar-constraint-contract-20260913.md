# Next bounded reduction experiment: quadratic scalar constraints

Status: proposed computation. No result is claimed by this contract.

## Precisely specified class

Take one ordinary scalar U, no extra geometric variables or compensators,
and impose constant-coefficient Lorentz-covariant constraints homogeneous
of order two in the spinor derivatives. After separating their fixed
translation anticommutator, the antisymmetric derivative channels are

    Exterior^2(S_32) = 1 +165 +330.

These are the scalar, three-form and four-form gamma channels, each with
multiplicity one. This inventory appears in the low-level analysis of
Gates, Hu and Mak, https://arxiv.org/pdf/2002.08502 . A nonzero equivariant
projection on a channel imposes that full channel, not an arbitrary
noncovariant subset of its components. This makes the homogeneous
constraint inventory finite within this class.

The separate translation-vector channel would impose partial_a U=0 and
is not a candidate for an unrestricted-momentum off-shell gravity module.
Do not silently add momentum-dependent coefficients or higher derivative
orders to the present class.

## Avoid expanding the2^32-component scalar superfield

At a timelike momentum, the32 spinor derivatives form a nondegenerate
Clifford algebra. Quadratic antisymmetric combinations act through the
orthogonal Lie algebra of its32-dimensional generating space.

For each of the165 and330 channels, compute the Lie closure of its
quadratic operators using the32-dimensional vector representation of
that orthogonal algebra. The actual32x32 Clifford/charge basis and
momentum metric must be joined explicitly. An unverified bit-mask model
alone is not a sufficient certificate.

If a channel generates the full496-dimensional orthogonal Lie algebra,
its simultaneous annihilator in any unital Clifford module is zero:
after diagonalizing the nondegenerate form, that Lie algebra contains a
bivector D_1 D_2 with nonzero scalar square, hence an invertible operator.
A vector killed by all initial constraints is killed by their Lie
commutators, and therefore cannot survive this invertible element.

This is a sufficient rejection test, not an assumption that either
channel has full closure. Preserve a non-full closure if one is found.
The scalar channel by itself is a separate case and cannot be excluded
merely because either larger channel fails.

## Deliverables and exact scope

- explicit input channel bases and antisymmetry checks;
- exact commutator witnesses and an independently verified closure basis;
- a completeness/stabilization test for the finite Lie algebra;
- a broken-generator or sign control;
- conclusion at the tested timelike fiber, with the Lorentz/homogeneity
  argument required before extending to all non-null momenta.

A no-annihilator result at non-null momentum rejects an unrestricted-
momentum off-shell candidate in this class. It does not exclude on-shell
solutions with Fourier support on a characteristic locus, constrained
quotients with gauge equivalences, non-scalar parents, compensators,
higher-order constraints, or all constructions. Do not confuse the
polynomial-symbol kernel with the space of distributional wave solutions.

The other track now has a normalized leading three-form source
representative. Its next comparison should use the published recursive
superfield expansions, rather than rediscovering those equations:
Ben-Shahar and Guillen, https://arxiv.org/abs/2305.19898 . Their gauge and
on-shell assumptions must be retained in any comparison with our full
component/gauge/equation complex.
