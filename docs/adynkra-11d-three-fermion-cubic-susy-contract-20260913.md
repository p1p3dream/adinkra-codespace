# Three-fermion cubic supersymmetry contract

Test the complete 128 x 128 x 128 physical gravitino basis at the three
bound complex null momenta, against all 32 constant supersymmetry
parameters. This is 67,108,864 complex rows, not sampled polarizations.
The three transported bases have denominators 1, 2 and 8. Their product
is a common factor in every cyclic term and is cleared uniformly.

Use the already fixed covariant Rarita-Schwinger coefficient 1 and Pauli
coefficient 1/192. For each cyclic ordering (i,j,k), vary the bosonic leg
of these cubic actions using the bound BF map on gravitino i. Let B8 be
eight times the antisymmetrized first metric variation of the covariant
RS kinetic density, including its trace term. Let Mhat be the existing
normalized Pauli matrix evaluated on d(BF_A psi_i). The Ward identity is

  sum_cyclic [psi_j^T B8(BF_h psi_i) psi_k
              + 4 psi_j^T Mhat(d(BF_A psi_i)) psi_k] = 0.

The three cyclic permutations of the Grassmann field labels have positive
sign. All coupling and normalization factors are fixed before the run.
A failure is reported as a failure, not repaired by refitting couplings.

Factor through all 66 symmetric metric and 165 three-form coordinates.
Use exact signed int8 limbs with int32 tensor-core products, guarded before
packing. Replay both contraction stages with independent DP4A products.
No floating-point rank, approximate zero or sampled final-row coverage.
Keep CPU work to compilation, orchestration and artifact IO.

Passing closes this declared on-shell constant-parameter cubic Ward test.
It does not supply nonlinear transformations, quartic completion, an
auxiliary-field completion, a BV master action or irreducibility.
