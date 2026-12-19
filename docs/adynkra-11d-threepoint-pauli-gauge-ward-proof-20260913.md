# Two-structure Pauli gauge Ward certificate

Status: all four GPU modes passed and were retrieved. The following
coefficient result is bound by the dedicated Pauli gauge Ward receipt.

## Declared action ansatz

Use the fixed component Majorana convention and full-index contractions:

    I6 = F_abcd psi_e^T C Gamma^(efabcd) psi_f,
    I2 = F_abcd (psi^a)^T C Gamma^(bc) psi^d,
    S_P = integral (g I6 + b I2).

The antisymmetrized rank-six gamma product vanishes if any indices repeat.
The rank-two gamma product uses increasing b,c indices in the producer.
Both spinor bilinears have symmetric C-Gamma matrices, and the vector
slots are antisymmetric, giving an antisymmetric full fermion matrix.

No completeness claim is made for this two-structure ansatz among all
possible Pauli terms modulo field redefinitions, gamma-trace terms or
Euler-exact terms. Its remaining overall coefficient g is not fixed here.

## Gauge variation and exact coefficient columns

Replace the gravitino on the p leg by p_e epsilon, with arbitrary epsilon
in the full 32-dimensional spinor space. The q leg is any of the complete
84 physical three-form polarizations and the r leg any of the complete
128 gravitino polarizations. Use the already bound noncollinear complex
null triple p+q+r=0 and the denominator-8 gravitino representatives.

The first column x uses increasing four-form coordinates and the ordered
rank-six product. The second column y uses the increasing b,c sum with
all metric and four-form permutation signs retained. The physical gauge
variation of the ansatz is

    (48 g x + 4 b y)/8.

The factor24 in the first structure is the full four-form permutation
factor. The factor2 in the second is the increasing b,c sum. Both receive
factor2 from varying the antisymmetric fermion bilinear. The denominator8
is only the stored gravitino basis normalization.

There are84*128*32=344064 complex rows. Every one is evaluated exactly
on device. The code fits y/x using an integer real-component inner product,
then verifies the resulting relation independently on every real and
imaginary coefficient. No rank is inferred from individual basis failures.

## Recorded result

The fit is y=-x, with zero residuals on all344064 complex rows. The first
column has squared norm374784 and there are7872 nonzero complex rows.
Both columns have maximum real or imaginary component8. Consequently

    b=12 g

is the unique relation in this two-parameter ansatz that satisfies the
checked gauge Ward identity. Dropping or changing the second coefficient
leaves the recorded nonzero controls. All four validation modes have
payload SHA256
2dadeba7463aed53a305b57314e3bc5f169809a244e41465e3df0051dcde7add.
The normal executable took approximately0.198 seconds.

Before evaluation the producer verifies the two nonzero field-strength
supports per q polarization and all signed-permutation gamma/charge rows.
The conservative coefficient bounds are352 and96, respectively. Summed
norms are below10^11 and the subsequent coefficient residuals fit signed
64-bit arithmetic. No floating-point or modular reconstruction is used.

## From the fixed frame to generic noncollinear kinematics

The displayed structures are Lorentz covariant and polynomial. Any ordered
pair of linearly independent, mutually orthogonal complex null vectors can
be completed to a Witt basis. Mapping those bases gives an orthogonal map
between any two such pairs; its determinant can be corrected on the
nondegenerate complement. Thus the complex special orthogonal group acts
transitively on this noncollinear three-point momentum locus.

The physical bases are complete, and epsilon ranges over all32 spinors.
Their exact Ward identity therefore transports to that whole locus. This
is an analytic orbit argument, not an additional momentum sample. No
separate claim about zero-momentum enlarged Euler fibers is made here.

The three-form gauge variation vanishes because the vertex depends only
on F. Exchange of the two fermion slots gives the analogous fermion-leg
identity. These are on-shell linear gauge Ward statements.

## What remains

This fixes a familiar relative Pauli coefficient within a stated ansatz.
It does not fix its overall strength, derive the Chern-Simons coupling,
verify the A,A,psi global supersymmetry Ward sector, construct nonlinear
supersymmetry transformations, or prove the full local BV master equation.
It is not a new interaction, an off-shell formulation, or irreducibility.
