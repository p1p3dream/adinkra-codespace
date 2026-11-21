# Complete constant four-form-to-fermion supersymmetry chain block

Date: September 12, 2026.

## Scope

Over T=Q[p_0,...,p_10], this constructs all eight components of the
constant G-to-F supersymmetry chain map between the finite physical
resolutions in suites66 and68. The augmentation is the physical
Phi/30 map of suite63, not a changed normalization. Together with
suite70 this supplies the two constant A1 sector blocks, 18 of36
sector/stage positions. The two momentum-linear blocks and all higher
closure coefficients remain unfinished. No off-shell completion or
unrestricted irreducibility claim follows.

This is a coefficient certificate plus its interpretation, not an
independent mathematical review of the preceding suites.

## Coordinates and the exported maps

The source at chain level i is the sum of forms of degree 4-i and4+i
within 0..11, with the degree4 term counted once. Its dimensions are
330,627,517,341,166,55,11,1. Source masks J are in numeric order.
The target uses the Clifford-rotated exterior coordinates of suite66:
Y_I=S_I y_I, where S_I is the ordered product of lower-index gamma
matrices and |I|=i+2. Target masks I are in lexicographic tuple order.
At level0 use im Pi2, at level1 use im Pi3, and otherwise the full
exterior-spinor space. In rotated triple coordinates Pi3=I-J165/165.

Let U_i be the rational scalar matrix exported as an integer numerator
array and a common positive denominator. For every charge epsilon set

    (q_i A)_I = S_I sum_J U_i(I,J) Gamma_upper(J) epsilon A_J.

This compact factorization specifies every spinor and charge entry,
not a selection of charge evaluations. The gamma matrices are pinned
by the dependency chain and retained rotations in FERMRES1.

The output has denominators (30,330,2,2,2,2,2,2), after exact GPU common
GCD reduction. The maximum absolute normalized numerator is155.
Only valid rows and columns of each fixed-stride array are part of the
map; padding is zero. The binary GFCHAIN1 contains Stats, eight int64
denominators, eight column counts, eight row counts, source masks at
stride627, target masks at stride462, and eight int64 numerator arrays
of shape462 by627. Input rotations and differentials are hash-bound.

## Construction

Initially, before common-factor reduction,

    U_0(I,J) = -sum_(L subset J, |L|=2) P90_scalar(I,L) /180,
    P90_scalar(I,L)=90 delta_IL-10 |I intersect L|+2.

This is not assumed to match the physical convention: the GPU checks
it against all580800 signed-permutation columns of the recorded Phi/30.
Both the output spinor index and coefficient must match.

For i>0, form the scalar matrix Raw by applying the exterior Fischer
homotopy to q_(i-1) dG_i. The code reads every dG coefficient from the
sealed G4SEEDH1 input. For a in I, its contribution is

    (-1)^(i+1) dG_i(J,a).sign sign_at(J',a)
       * (1 if a in J' else eta_a) * U_(i-1)(I without a,J'),

where J' is the nonzero differential output. Terms with zero differential
are omitted. Gamma anticommutation gives this formula directly.

For i=1 multiply Raw on the left by

    (A90^2-422 A90+43900 I)/8580.

For i=2 multiply on the left by

    (B165^2-1416 B165+602640 I)/414720.

The matrices A90 and B165 are read from suite66, not recomputed with
independent conventions. For i>=3 divide Raw by i+2. All arithmetic,
common-GCD reduction, and checks occur on the GPU. These are constructive
formulas, but the certificate does not depend on trusting an untested
right-inverse argument: it checks every chain coefficient below.

## Exhaustive chain identities

Write K for a target mask at level i-1 and a for any of the11 momentum
variables. Both sides of dF_i q_i=q_(i-1) dG_i share the Clifford factor

    S_K Gamma_upper(a) Gamma_upper(J).

The GPU independently checks the gamma product reduction for every
source mask, axis, and spinor column, including the Lorentzian time sign.
The source differential contributes scalar

    dG_i(J,a).sign sign_at(J,a) eta_a^(a in J)
       * U_(i-1)(K,J xor {a}),

or zero if that differential coefficient is zero. The target scalar is:

- i=1: sum_(L pair, a notin L) P90_scalar(K,L) U_1(L+a,J)/90;
- i=2: -U_2(K+a,J), when a notin K, plus
  sum_(L triple, a notin L) U_2(L+a,J)/165;
- i>=3: (-1)^(i+1) U_i(K+a,J), or zero when a in K.

All pairs of rational expressions are compared by checked exact int64
cross multiplication. The counts at levels1..7 are respectively
379335,938355,1237830,843612,279510,39930,1815. They cover all source
columns, all output form rows, and all formal momentum coefficients.
The common Clifford factor then covers every spinor and charge, without
sampling momenta. The level1 column sums vanish for all627 inputs, so
q1 actually lands in im Pi3. q0 lands in im Pi2 by its full physical
Phi join and the previous projector certificate. Other targets are
unrestricted exterior-spinor spaces. The source ends at level7.

Thus the exported maps are a complete ordinary chain map inducing the
recorded physical supersymmetry block. In the total-parity convention
of suite69, use (-1)^i q_i for the corresponding A1 components.

Signed multiplication and accumulation include overflow checks; any
failure invalidates the report. A deliberately doubled left-hand side
fails836022 baseline equations, so the verifier detects changed map
normalization. Full memory/synchronization sanitizer runs and identical
ordinary payload replays are required by the sealing runner. Shared
memory use is checked to be zero for every launched kernel. Host work
is input/output, compilation, launch control, and provenance hashing.

## Dependencies

- `adynkra-11d-physical-parameter-supersymmetry-20260912.md`
- `adynkra-11d-fermion-finite-gauge-resolution-20260912.md`
- `adynkra-11d-fourform-finite-seed-homotopy-20260912.md`
- `adynkra-11d-finite-supersymmetry-homotopy-bound-20260912.md`
- `adynkra-11d-fermion-weyl-supersymmetry-chain-20260912.md`
