# Homogeneous quadratic scalar-constraint test at non-null momentum

Status: exact Lie-closure coefficients passed all four GPU modes. The
interpretation below is an analytic Clifford-algebra argument. It is not
an unrestricted irreducibility theorem or a no-go for characteristic
on-shell solutions.

## Complete class under test

The object is one ordinary Lorentz-scalar superfield U. Constraint
operators have constant Lorentz-covariant coefficients, are homogeneous
of order two in spinor derivatives, and introduce no compensators, gauge
quotients or additional variables. After separating the fixed translation
anticommutator, the independent derivative channels are

    Exterior^2(S_32) = 1 +165 +330,

with multiplicity one. Their coefficient tensors can be taken to be
C^(-1), Gamma^[3] C^(-1), Gamma^[4] C^(-1). Each is antisymmetric in its
spinor indices. The low-level inventory is Gates-Hu-Mak, section3.1,
equation(3.8), https://arxiv.org/pdf/2002.08502 .

Schur's lemma implies that a nonzero equivariant constraint in any one
of these inequivalent channels imposes the whole channel. Extra copies
of the same target channel do not give new kernels. Thus there are seven
nonempty subsets to consider in this precise homogeneous class.

The translation-vector channel imposes partial_a U=0 if included in
full. It does not supply unrestricted-momentum off-shell gravity.

## Join to the actual Clifford matrices

At a timelike momentum, choose the nondegenerate derivative bilinear
form M=C Gamma_0, with the harmless overall sign/scale absorbed into the
choice of momentum and derivative normalization. Write

    {D_a,D_b}=2 M_ab.

For an antisymmetric coefficient matrix K, define

    q_K = (1/4) sum_(a,b) K^(ab) D_a D_b.

Direct multiplication gives

    [q_K,D_c] = sum_a (K M)_ac D_a.

Consequently the quadratic Clifford operators form the orthogonal Lie
algebra of M, represented on its32 generating directions by R=K M.
There is no scalar ambiguity in this identification: commutators of
antisymmetric quadratic Clifford operators remain antisymmetric
quadratic Clifford operators, and K=R M^(-1) is unique.

For the three constraint channels, R spans respectively

    Gamma_0,  Gamma^[3] Gamma_0,  Gamma^[4] Gamma_0.

The GPU producer constructs these spaces from the pinned physical gamma
and charge matrices. It does not infer their Lie brackets from an
unverified abstract bit-mask algebra.

## Exact finite Lie certificate

A basis of1024 actual signed-permutation Clifford words is constructed.
Every Frobenius Gram entry is checked against32 times the identity,
proving linear independence of all1024 matrices. Every word product is
verified on all32 columns against its recorded target word and sign.
The metric-transpose involution splits the basis into496 M-skew and528
M-symmetric directions, with all column identities checked.

Counts:
-1048576 Gram entries;
-33554432 product-column identities;
-32768 metric-transpose column identities;
-497 generated-parent identities;
-32 deliberately reversed-product-sign residuals.

Closure progresses as follows:

    scalar:    1 ->1;
    three-form:165 ->375 ->495 ->496 ->496;
    four-form: 330 ->495 ->496 ->496.

The producer continues to a fixed16-round bound and verifies stabilization.
Every generated basis vector records an actual nonzero commutator of
vectors from earlier rounds. Parents are checked independently against
the full multiplication table. Every possible pair is tested in the
stabilized space. Thus the two larger channels each generate the entire
496-dimensional orthogonal Lie algebra, while the scalar channel does not.

All four payloads have SHA256
 d444c10d168abc6bc0a8f05865b4e62fb370e21f23b5db20e8aaf6473d710761.
The receipt is a finite matrix calculation, not a65536-dimensional spin
module calculation and not an expansion of U's2^32 components.

## Why either larger channel kills the non-null fiber

If all initial q_K annihilate u, their commutators also annihilate u.
Since either larger channel generates the full orthogonal Lie algebra,
every quadratic bivector annihilates u.

Over the complex numbers diagonalize the nondegenerate form M and choose
two orthogonal unit vectors. The corresponding Clifford generators have
D_1^2=D_2^2=1 and D_1 D_2=-D_2 D_1. Therefore

    (D_1 D_2)^2=-1.

This quadratic operator is invertible in every unital Clifford module.
It cannot annihilate a nonzero u. The simultaneous kernel of either the
three-form or four-form constraint channel is therefore zero at the
tested timelike momentum.

Lorentz covariance and homogeneity extend this conclusion to every
non-null complex momentum: a complex Lorentz transformation and nonzero
rescaling take it to the tested form, and rescaling the generators by a
square root preserves the kernel question for homogeneous quadratics.
Real solutions at real non-null momenta are included by complexification.
No such argument applies at null momentum, where M becomes degenerate.

Thus six of the seven nonempty homogeneous channel subsets have zero
non-null fiber. This excludes them as unrestricted-momentum off-shell
scalar reductions in the stated class. It does not exclude waves or
other solutions supported on a characteristic locus.

## The scalar channel really is different

Its vector-representation generator is Gamma_0, with square-1 and trace0.
It has sixteen eigenvalues+i and sixteen-i. In a Clifford Fock module
Exterior(C^16), its spin lift is proportional to i(N-8), where N is the
fermion number. Hence its kernel is the middle degree:

    dim kernel per irreducible Clifford module = binomial(16,8)=12870.

This is an analytic Fock-space calculation, not an additional GPU
spectrum replay. The full scalar superfield at a fixed non-null momentum
has2^32 Grassmann components. Since the nondegenerate Clifford algebra
on32 generators is Mat_(2^16)(C), this module consists of2^16 copies of
its unique ungraded simple module. The scalar quadratic constraint thus
has fiber kernel dimension

    2^16 binomial(16,8) =843448320.

This count only concerns the supertranslation Clifford algebra at a
fixed momentum. It is not a decomposition into irreducible Lorentz-
covariant supermultiplets, nor a construction of an off-shell gravity
formulation. The surviving scalar constraint requires further analysis;
it must not be falsely grouped with the two excluded channels.

## Explicit exclusions from the claim

Not covered: higher-order or inhomogeneous constraints, momentum-dependent
coefficients, non-scalar parents, extra geometric variables, compensators,
constrained gauge quotients, or characteristic/on-shell solutions. A
polynomial-symbol kernel is not the space of Fourier distributions
supported on a mass shell. No Gates scalar-U irreducibility theorem and
no new11D supergravity formulation follows from this bounded result.
