# Finite Koszul comparison circuit for the component/source complexes

Status: analytic finite-chain-map construction, with a small GPU
sign/normalization benchmark. The full11D map has not been coefficient-
expanded. Additional supersymmetry-equivariant comparison homotopies
have not been exported. This note concerns the underlying local complexes;
the separate source-pairing degree-gate note supplies the minimal trace join.

## Inputs

Use the bound 1386-component operator D(lambda,p), its physical odd parity,
and its ordinary component differential d(p)=D(0,p). The existing exact
certificates give D^2=f_v(lambda)p_v and d^2=0. Let R=Q[lambda_1,...,lambda_32],
T=Q[p_0,...,p_10], Gamma=R/(f_0,...,f_10), and let theta_1,...,theta_32 be odd.
All operator products below use super tensor signs, not unsigned matrix
multiplication on the theta coefficients.

Introduce the intermediate complex

    B = T tensor R tensor Exterior(theta) tensor E,
    k = sum_a lambda_a partial_(theta_a),
    t = sum_(a,b,v) lambda_a (C Gamma^v)_ab theta_b p_v,
    delta = k - t + D(lambda,p).

Here {k,t}=f_v p_v, k^2=t^2=0. The odd D anticommutes with k and t because
it acts on the separate E factor with the super tensor sign. Therefore

    delta^2 = -f_v p_v + D^2 = 0.

This uses the full certified curved identity, not only p=0.

## Explicit finite inclusion of components

On a monomial of total lambda-plus-theta degree N>0, define

    h = (sum_a theta_a partial_(lambda_a))/N;

set h=0 for N=0. The denominator is the degree of the monomial to which
h is applied, not a fixed field degree. The Koszul identity is

    k h + h k = 1 - i pi,

where i includes coefficients independent of lambda and theta, and pi
sets lambda=theta=0. Also h^2=0, h i=0 and pi h=0.

The odd d anticommutes with h. Thus these data retract (B,k+d) onto (T E,d).
Perturb by

    V = D(lambda,p)-d(p)-t.

Every V coefficient has positive lambda degree. No V term lowers theta
degree, while every nonzero h raises it by one. Therefore

    (h V)^33 = (V h)^33 = 0.

The positive-homotopy convention above gives the finite inclusion

    I = sum_(j=0)^32 (-h V)^j i.

There are no inverted momenta and no formal infinite derivative series.
Each factor is a defined polynomial differential operation. The bound
32 is uniform over the entire component space. Since pi V=0, the
transferred differential is exactly d and the transferred projection
remains pi. Homological perturbation gives

    delta I = I d,  pi I = 1,
    delta H + H delta = 1-I pi,
    H = sum_(j=0)^32 (-h V)^j h.

The nilpotence proof, not an observed run of zero coefficients, is the
stopping certificate. A conservative bound on momentum order in I is64,
since V has momentum degree at most2. Sharper bounds are possible but are
not needed for locality.

## Actual map to the scalar pure-spinor source

Let epsilon:B->T tensor Gamma tensor Exterior(theta) project E onto F0,
the outer scalar, and reduce lambda modulo the eleven f_v. On the target
use Q=k-t and the same overall ghost/parity shift as in the previous
source comparison.

The only row of D entering F0 is (f_v). Hence epsilon D=0 modulo I, and

    epsilon delta = Q epsilon.

Consequently the concrete finite circuit

    Phi = epsilon sum_(j=0)^32 (-h V)^j i

satisfies Q Phi = Phi d. It maps the actual equation-bearing component
complex to the known scalar pure-spinor source. The direction matters:
this is not a map from an ordinary unconstrained scalar U onto the
physical multiplet.

## Why epsilon is a quasi-isomorphism without momentum localization

This second argument uses the bound exact zero-momentum free resolution
F0,...,F9 with differential D0=D(lambda,0), and its published Betti
completeness premise. Forget R-linearity for the purpose of choosing a
contraction. Over Q, choose graded vector-space splittings of this exact
augmented complex, giving a homotopy h_F which raises F-index by one.
The augmentation is epsilon_F, and an inclusion chooses representatives
of Gamma in F0. Such splittings are momentum independent. No R-linear
splitting of the nonfree module Gamma is asserted.

Tensor the contraction with T and Exterior(theta). Perturb D0 by

    W = k-t+D(lambda,p)-D0.

The k and t terms preserve F-index. Every nonzero momentum-dependent
block of D-D0 strictly increases F-index:

- s and r and their transposes increase it by1;
- K_B and K_F and their transposes increase it by1;
- E_F increases it by1, while E_B increases it by3;
- the momentum-linear FB blocks of q and q^T increase it by1.

All H blocks and constant BF blocks are already in D0. Thus W never
lowers F-index and h_F W raises it strictly. Since 0<=F-index<=9,

    (h_F W)^10 = (W h_F)^10 = 0.

The perturbation series is uniformly finite. Projection stays epsilon_F,
since epsilon_F W h_F=0. The transferred differential is exactly Q:
all higher terms have positive F-index and are killed by epsilon_F,
and the F0 part of W is k-t. Hence epsilon is a quasi-isomorphism over T,
not only after completing or localizing in p. In combination with the
explicit retraction I,pi, this proves Phi is a quasi-isomorphism of the
underlying local complexes. The existence proof of h_F does not export
its coefficients or an explicit inverse circuit on Gamma.

## Initial normalization checks

At p=0, Phi on F0 is1. On the vector F1 it is

    Phi(e_v) = -sum_(a,b) lambda_a (C Gamma^v)_ab theta_b.

This follows by applying -h to D0(e_v)=f_v and using symmetry of C Gamma^v.
The extra t term cannot contribute at p=0. The scalar remains1 also at
nonzero p: h kills the lambda-independent d contribution, and h t(1)=0
because C Gamma^v is symmetric while theta_a theta_b is antisymmetric.
Writing h_raw=theta partial_lambda, one has {h_raw,t}=0 and h_raw^2=0.
Thus h t h=0 and h t i=0, so the t contribution drops out of this
inclusion circuit. Do not assert {h,t}=0: the Euler denominator changes
when t raises total degree by2. Retaining t explicitly in V is useful
for auditing delta^2 and the perturbation argument.

For an F_i generator of internal resolution degree j, the p=0 source
representative has theta degree i and lambda degree j-i. In particular,
the terminal scalar has degree lambda^7 theta^9. This is compatible with
the known source trace degree but does not compute its normalization or
prove a pairing match.

## Required next checks and boundaries

1. Independently exercise the super signs and h denominator convention
   on a small exact curved-resolution benchmark, including a broken-sign
   control. Do not label a formula-only circuit as a coefficient replay.
2. Implement selected 11D source representatives from this circuit, then
   compare their normalization and products with the actual source trace.
3. Export supersymmetry-equivariant comparison homotopies if the desired
   deliverable is more than a map of the underlying local complexes.
4. Keep source-pairing transport, constrained scalar-U reduction,
   irreducibility, and nonlinear interactions marked open.

Related primary framework: Elliott, Hahner and Saberi, section3.4,
https://arxiv.org/html/2205.14133#S3.SS4 . The finite two-filtration argument
above is stated explicitly to avoid treating their categorical
comparison alone as an exported polynomial-symbol computation.

## Benchmark receipt, 05:10 UTC

finite_koszul_comparison_benchmark_v1 passed memcheck, synccheck, normal
execution and replay, with197568 coefficient checks over F_65521 and8
wrong-sign control residuals. Every replay payload has SHA256
77672c7de2d4306925e7f57e5a2a627487d882e23034e83e204f80d658407048.
The benchmark uses f=(lambda_1^2,lambda_2^2) and
D=sum f_i partial_eta_i + p_i eta_i. It checks the finite inclusion,
chain map before and after augmentation, nilpotent tail, explicit source
representatives, square-zero identity and broken-sign detection.
It is a small sign/normalization benchmark, not a full11D expansion.
The11D finite-circuit identity remains the analytic perturbation proof
using the separately certified D^2 identity.
