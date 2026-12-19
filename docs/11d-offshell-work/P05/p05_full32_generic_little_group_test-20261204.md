# Generic little-group veto for two specified off-shell carriers

**Verdict:** At a geometric non-null momentum, neither the ordinary ghost-three field/gauge quotient nor the Cartan pullback field/gauge quotient is simple for the 32 charges and the connected little group together. This is before Euler equations. It is a veto on the unrestricted carriers, not on a smaller physical carrier, and is not a construction of a regular splitting over all momenta.

## The invariant subspace

Use complex coefficients. Write A for the gravitational pure-spinor coefficient ring, B for the closed Cartan-orbit ring and I for the kernel of A to B. Set T to the full theta exterior algebra, of dimension L = 2^32. For R = A or I the fibre is V = (R_3 tensor T) / d_p(R_2 tensor T). For the pullback J this description with R = I is valid off the null cone: the relative differential is invertible from the parameter to the field slot, so each relative field can be gauged to zero with no residual relative parameter. The remaining charges and spin action on ideal fields are the ambient ones. See the [finite atlas](p05_full32_cartan_finite_atlas-20261203.md).

At rest, let z be the product of ten orthonormal transverse Clifford vectors. It is central in Spin(10), with z^2 = -1. The scalar spin element -1 acts by -1 on homogeneous cubic spinor coefficients. Thus z on R_3 has eigenvalues in {i,-i}. Their multiplicities are equal: an element of Spin(11) reversing one transverse direction and the momentum direction conjugates z to -z, and preserves both coefficient spaces A_3 and I_3. This uses a transporter only to count coefficient dimensions, not as a little-group symmetry of the fixed momentum.

Let U be the image of (R_3)_{+i} tensor T in V. All 32 spacetime charges operate on theta at fixed momentum and preserve this raw subspace. The connected little group preserves it as well. The genuine gauge image is invariant; hence U is invariant in V. **The coefficient-only projector need not preserve the gauge image:** the proof uses its subspace image, not a descended projector. If h = dim R_3 / 2 and g = dim R_2, both dim U and dim(V/U) are at least (h-g)L, because the entire incoming gauge image has dimension at most gL.

| Coefficients | Degree 2 | Degree 3 | Each cubic half | Lower bound on both image and codimension |
|---|---:|---:|---:|---:|
| Ordinary A | 517 | 5632 | 2816 | 2299 L |
| Ideal I | 55 | 1408 | 704 | 649 L |

The [arithmetic checker](../../../scripts/offshell11/p05_full32_generic_little_group_test.py) recomputes the ordinary dimensions using the archived no-linear-syzygy premise, evaluates the B5 Weyl dimension for B, and compares with the [restriction receipt](p05_full32_cartan_restriction_rank-20261203.json). Thus on each carrier U is nonzero and proper even if every possible gauge direction is used. In V = S tensor M the Clifford simple S has dimension 65536, so U gives a proper little-group invariant subspace of M. No dense matrices or field equations are used. This establishes geometric generic reducibility; the chosen half may be exchanged under descent. It does not decide a rational or real global splitting.

## Consequence for the metric work

The 104-coordinate fixed-pair chart tests a correction on a chosen sector. It does not cut either carrier down to a named invariant subquotient. A section isomorphic to the whole ordinary quotient inherits ordinary generic reducibility. For a new strong-simplicity candidate, specify its inclusion, relations and actual gauge at non-null momentum; apply the invariant-image test to that specific subquotient, and check separately that its regular null specialization retains the ordinary wave. A simple physical solution fibre is compatible with the two negative off-shell results here.
