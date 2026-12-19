# Which gravitino wave blocks can a local splitting select?

The [transport calculation](p05_doublet_pair_transport-20261202.md) supplies two charge-invariant, normally orthogonal 16|16 wave blocks. This does not make them separately selectable by a covariant field projector. We tested their actual limiting wave coordinates, not just their characters.

At zero tilt let T keep precisely the components of the old three-form with two external indices (among 0,...,4), setting all other fields to zero. T preserves the signed field space. At the reference null wave it preserves gauge and commutes with the time-gauge section; the checker verifies both identities directly. For each boson wave space W we compute the exact dimension of W+TW. It equals dim W precisely when the two-form part belongs to W separately.

| W | dim W | rank T on W | dim(W+TW) |
|---|---:|---:|---:|
| Either untilted gravitino seed | 6 | 3 | 9 |
| Both untilted seeds | 12 | 6 | 18 |
| Either completed block in the limit | 16 | 6 | 22 |
| Sum of the completed blocks | 32 | 6 | 32 |

Thus neither combining just the two gravitini nor completing just one of them removes the mixing. The full signed boson wave space does pass this test: its two-form and complementary parts have dimensions 6 and 26. This does not give it an off-shell action.

Starting from either completed 16|16 and repeatedly adjoining the two-form projections of the bosons and all eight transported charge images gives **16|16 → 22|16 → 22|30 → 32|30 → 32|32**, then stops. These are ranks on actual quotient coordinates. Hence the full 32|32 is the smallest space stable under both operations containing either of the specified blocks, not just an example that passes. This is a result at the common limiting fibre with the rescaled transverse charges; T has not been assumed to be a gauge projector at nonzero tilt.

## Why this forbids a specific local projector

Consider an endomorphism of the original signed field/gauge complex which is regular at the reference null momentum, respects the old gauges, preserves Euler solutions, and is covariant under the five-dimensional external Lorentz group at zero tilt, without a preferred external vector. At a timelike momentum the boson gauge quotient has only spatial scalars, vectors and two-forms: in this nonzero internal weight there is no purely external graviton or purely external three-form. The two-forms transform as (3,1)+(1,3) under Spin(4); the other fields give only (1,1) or (2,2). Hence every equivariant quotient endomorphism commutes with T at every timelike momentum. This uses the little group and ordinary gauge, not the equations of motion.

The same commutation holds on the quotient at the reference null wave by continuity from timelike momenta at zero tilt. Indeed in a chart with nonzero time component the ordinary form and metric gauges have constant rank: form gauge is exterior multiplication by a nonzero momentum and the charged metric vectors have gradient gauge. The temporal section uses no inverse wave operator. Consequently the image of a regular, covariant physical projector inherited from this gauge complex would be T-stable. Each proposed 16-dimensional boson image fails by six dimensions. In particular a projector regular in the tilt cannot have either specified block as its limiting image if its induced action on waves extends there with that image. This conclusion does not assume retained internal SU(3).

This excludes these two projectors on the **unchanged** ordinary complex under the stated external covariance. It does not exclude other linear combinations of equal charge modules, a larger gauge complex, a singular slice limit, or an action whose entire physical space contains both blocks. Distinguish an internal physical submodule from an off-shell covariant summand. The bare untilted 40|40 character count is not a finite-tilt construction.

[Exact output](six-completed-form-projection-20261202.json) and [checker](../../../scripts/offshell11/p05_six_completed_form_projection.py).

**Independent review:** A separate reader audited the proof, checker source, output and transport assumptions, without rerunning the checker. The commutation argument needs an endomorphism defined on fields modulo gauge **before** imposing Euler equations, regular on a neighborhood approaching the null point in a chart with nonzero time component. An endomorphism defined only on solutions has no such timelike test. For the tilt limit one also needs the continuous constant-rank wave-space limit in the chosen regular trivialization and finite limits of the rescaled transverse charges. With those hypotheses the 32|32 minimum holds for a space containing an entire specified block. It is neither a minimum for all embeddings nor a construction at 32|32.

**Subsequent result for other embeddings:** The [complete one-form commutant calculation](p05_doublet_projector_commutant-20261202.md) closes the different-linear-combination loophole on the same regular complex. In Fock coordinates the eight charges generate Mat16 ⊗ I4. Write the bosonic one-form projection (zero on odd coordinates) in 4-by-4 coefficient blocks between Fock words. Those blocks with the identity span Mat4. Indeed, multiplying the projection on each side by Fock matrix units isolates each coefficient in any chosen Fock slot. The joint associative algebra is therefore Mat16 ⊗ Mat4 = Mat64 over the complex numbers. This explains why there is no proper common invariant image, without assuming an invariant complement. The checker replay matched the receipt byte for byte, including both nonzero minors. This is a result for the augmented wave operators, not irreducibility under the charges alone. A changed field/gauge resolution and singular limits remain separate.

The [opposite-weight reality calculation](p05_doublet_real_commutant-20261202.md) separately tests mixing the +1 and −1 sectors. The real pair admits no nontrivial real invariant image in the stated class. This is not a claim that its complexification remains simple.
