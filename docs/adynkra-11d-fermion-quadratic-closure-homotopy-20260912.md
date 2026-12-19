# Complete fermion quadratic supersymmetry homotopy

## Scope

This certificate exports all nine constant F-to-F A2 matrices and verifies
quadratic closure at all ten fermion source levels, including the terminal
condition. It uses the complete528-dimensional symmetric charge space.
It is not an off-shell auxiliary completion or an irreducibility theorem.
The W-input quadratic blocks and higher closure remain separate tasks.

## Pinned coordinates and complete charge basis

Use the existing FERMRES1 Clifford rotations S_I, charge conjugation C,
projectors Pi2 and Pi3, and minimal finite fermion resolution. A rotated
spinor-form coordinate is y_I=S_I^{-1}Y_I. Let

    b_T(xi)=xi^T C S_T^{-1} xi,  |T|=1,2,5.

The GPU checks the Frobenius Gram matrix of all1024 words with |T|<=5:
it is32 times the identity. This proves completeness in Mat32. All528
symmetric spinor-pair monomials then satisfy, entry by entry,

    xi xi^T C = (1/32) sum_T b_T S_T.

There are540672 reconstruction checks. In particular this is not a
rank estimate, a random charge evaluation, or a highest-weight sampling
argument. The pinned gamma matrices obey eta0=-1 and eta_a=1 otherwise;
S_T is a lower-index word. Thus

    w=xi^T C slash(p) xi = sum_a p_a b_{a}.

Write s(A,B) for the exact sign in S_A S_B=s(A,B)S_(A xor B).
The code verifies this multiplication for all2048 squared word pairs on
all32 spinor columns. For disjoint-label masks the sign is the ordinary
Clifford permutation sign, with eta0 on a repeated temporal label.

## Both square paths

The incoming sealed GFCHAIN1, FGCHAIN1, and WFCHAIN1 matrices are used
without changing their normalization. The FW block is the sealed
q_FW=-2 P_W M, with M(Y)_(J|B)=xi^T C S_B Y_J. The proved source relation
q_WF P_W=q_WF removes the intervening Weyl projector, not the physical
source projector on the fermion input.

Each coefficient of b_T p_a in q_GF q_FG + q_WF q_FW has the common
spinor matrix S_(T xor {a}). The two remaining scalar contractions are
computed by GPU matrix products. For the GF path, the weight on a G form K
is

    eta_K s(K,K) chi(K,T),
    chi(K,T)=(-1)^(|K||T|-|K intersection T|).

The FG coefficient additionally receives s(K,{a}); the final common
factor is s(T,{a}). For the Weyl path the coefficient with source J and
pair B receives s(J xor B xor {a},J xor B)s(B,J). Its55-term contraction
uses the charge character chi(B,T), followed by chi(J,T)s({a},T).
The factor-2 in q_FW is retained. This is an exact reformulation of both
matrix products using the certified Fierz identity and word multiplication.

## Recursive equation and minimal-source projectors

At fermion source stage i, form degree is i+2. The ordinary A1 maps carry
the total-complex sign(-1)^i, which cancels in A1 squared. Define

    R_i = w P_i - q_GF,i q_FG,i - q_WF,i q_FW,i - H_(i-1) d_i,
    d_(i+1) H_i = R_i,
    H_-1=H_9=0.

Here P_0=Pi2, P_1=Pi3, and P_i=I for i>=2. In rotated scalar coordinates,
Pi2=P90/90 and Pi3=I-J165/165. Using an ambient identity at the first two
stages would be wrong. The GF path is absent at i=8,9.

An H coefficient has the spinor factor S_T. Left multiplication by the
differential contributes(-1)^i eta_a s({a},T); right multiplication in
H_(i-1)d_i contributes(-1)^(i+1) eta_a s(T,{a}). Every sign and both
rational denominators are retained in the scalar residual.

The implementation explicitly checks H0 Pi2=H0, Pi3 H0=H0, and
H1 Pi3=H1. Therefore the projected source differentials can be removed
in the H_(i-1)d_i compositions exactly where used. Later source terms
are full exterior powers, with no exceptional source projector.

## Constant lifts and complete verification

After removing the common left Clifford factor from R, form the ordinary
Koszul adjoint contraction E. For the first two stages use the already
certified scalar matrices A90 and B165:

    H0 = (A90^2-422 A90+43900) E R0 /8580,
    H1 = (B165^2-1416 B165+602640) E R1 /414720.

The signed contraction is included in E. These are the constant-degree
inverse polynomials already used for the complete G-to-F chain. On each
remaining nonterminal stage use E R_i/(i+3). All candidate lifts are
verified against the actual projected differentials, coefficient by
coefficient, so the certificate does not rely on an untested inversion
formula. At i=9 the entire residual is required to vanish.

All528 charges, eleven momentum coefficients, and ambient source and
target form coordinates are covered. The source projectors identify the
minimal modules, and the explicit projection checks ensure the exported
matrices descend to them. The terminal residual is checked separately.

## Exact arithmetic and GPU implementation

Charges are streamed in batches of at most64. Both unlimbed square-path
FP64 products are exact integer operations, not floating approximations:

- GF inputs have absolute bounds200 and2000, inner dimension at most627;
- WF inputs have absolute bound8000000, signed unit charge characters,
  and inner dimension55.

The absolute sum of products is below2^53 in every case. Finite, integral,
and magnitude gates check returned coefficients. The inverse-polynomial
products use signed15-bit limbs, inner dimension at most330, and checked
int64 recombination. All coefficients, denominators, gcd normalization,
residual checks, and packing checks are computed on the GPU. Arithmetic
outside declared bounds fails the certificate. Payload packing to int32
is checked by exact round trip and does not change computation precision.

Host work is limited to compilation, launches, input/output, serialization,
and provenance hashing. Custom kernels are checked for zero shared memory;
cuBLAS library kernels can use shared memory and are covered by complete
memcheck and synccheck runs. This is not a claim of continuous GPU
saturation or zero host utilization.

## Payload and validation

FFA2HOM1 begins with three int32 values:528 charges, batch limit64, and
nine homotopy levels. Next are the528 charge masks in ascending numeric
order. For each charge batch and level0..8, a record contains five int32
values(first charge,batch count,level,target form count,source form count),
one positive int64 common denominator, then int32 coefficient numerators
in(charge,target form,source form) order. Form bases have the same
lexicographic order as the incoming resolution. Final FullStats binds the
complete coverage counts. Different batches may use different reduced
common denominators, with no loss of exactness.

Full memory checking, synchronization checking, two ordinary runs, exact
payload/report replay, and source/input provenance gates are required by
the runner. Retrieval audits verify integrity, not independent mathematical
peer review. The earlier exploratory first-stage report is not an input
certificate and cannot substitute for these gates.
