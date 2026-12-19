# Complete polynomial curved lift on the component equation complex

Status: all required coefficient products passed. This proof assembles
those products; final artifact-bundle sealing is a separate receipt.
This is not the earlier curved action on the fixed on-shell resolution.

## Definitions and normalization

Let T=Q[p_0,...,p_10], and use the ordinary coefficient complex

    C0 -> C1 -> C2 -> C3 -> C4 -> C5 -> C6 -> C7,

with ranks1,11,98,583,583,98,11,1 and forward maps

    d=(s,r,K,E,K^T,r^T,s^T).

The total rank is1386. Transposes in this note are ordinary coefficient
transposes at the same formal momentum, not physical formal adjoints.

For each charge a, let

    q_a=(0,0,Qg_a,Qf_a,Qf_a^T,Qg_a^T,0,0).

Previous full polynomial checks give d^2=0 and d q_a=q_a d. The symmetric
binary homotopies h_ab are the backward maps

    (H3_ab,H2_ab,H_ab,J_ab,H_ab^T,H2_ab^T,H3_ab^T),

and satisfy

    {q_a,q_b} - 2 (C Gamma^v)_ab p_v I = d h_ab + h_ab d.

Use physical denominators23760 for H3,2160 for H2, and216 for H and J
when their numerators are put in the common convention: H's vector-ghost
rows are3 times the raw bosonic array, two-form-ghost rows4 times that
array, and spinor-ghost rows4 times the raw fermionic H array. J's numerator
is4 times its raw fermionic array. These conventions are already used by
the component binary-closure and global-product certificates.

Introduce32 commuting variables lambda_a, set

    q(lambda)=sum_a lambda_a q_a,
    H(lambda)=1/2 sum_(a,b) lambda_a lambda_b h_ab,
    w(lambda,p)=sum_(a,b,v) lambda_a lambda_b (C Gamma^v)_ab p_v.

Equivalently, an unordered quadratic pair has weight1 on the diagonal
and2 off the diagonal, followed by the common factor1/2 in H. Thus the
binary identity is q(lambda)^2-w I=d H+H d.

Let S act on C_i by (-1)^i. Define the ordinary polynomial matrix

    D = d + S q(lambda) - H(lambda).

No claim about physical BV parity is needed to multiply these matrices.
A physical grading and symplectic pairing must be joined separately.

## Exhaustive cubic and quartic coverage

The new constant global-product certificate gives:

    H3 H2=0, H2 Qg_BF=0, H2 HB=0,
    HB Qf_BF-Qg_BF HF=0,
    Qf_BF J=0, HF J=0.

Scalar nonzero normalizations on entire products do not affect their
vanishing. Relative HB/HF normalization is the common216 convention and
is essential. J is symmetric by the full earlier transpose scan.

The only additional momentum-dependent cubic block is

    Qg_FB(p) HB-HF Qf_FB(p)=0.

component_momentum_cubic_coherence_v1 checks all5984 commuting cubic
charge monomials and all11 independent momentum coefficients. Both FB
maps are loaded or generated in their six-times-physical convention;
that common factor cancels between the two sides. Every input-support
assumption is checked entrywise. Independent monomial ranking and output
support counts guard coverage. The result has15205344 evaluated possible
coefficients, zero residuals and702784 wrong-sign control residuals.
The remaining coefficients are structural zeros under the verified grading.

These checks imply q H-H q=0 at every backward arrow:

- C2->C1 uses H2 Qg_BF; the other parameter block is structurally zero.
- C3->C2 has exactly the two displayed HB/HF identities, one constant
  and one momentum-linear.
- C4->C3 uses Qf_BF J and its transpose. The momentum-linear blocks are
  structurally zero because J has only a fermion-to-fermion block.
- The right-hand arrows are the ordinary transposes of these identities.
- Both exterior scalar/vector positions have zero q.

Likewise H^2=0 follows from H3 H2, H2 HB, HF J and their transposes.
There are no omitted higher-charge products: D has degree at most2 in
lambda, so its square has degree at most4.

## Curved identity

Since S anticommutes with d and H, and commutes with q, we have

    (S q)^2=q^2,
    d S q+S q d=S(q d-d q)=0,
    S q H+H S q=S(q H-H q)=0.

Therefore

    D^2 = d^2 + q^2 - (d H+H d) + H^2 = w(lambda,p) I.

This is a global polynomial identity over Q[p,lambda], including p=0
and all singular momentum loci. On imposing all eleven gravitational-
spinor quadrics lambda C Gamma^v lambda=0 it becomes D^2=0. Alternatively,
D is a matrix factorization of the scalar polynomial w, after assigning
the appropriate algebraic parity. This note does not identify that parity
with the physical BV parity without a separate convention check.

## Zero-momentum resolution comparison

At p=0, d vanishes. Reorder the same1386 basis directions as

    F0: C0 scalar
    F1: C1 vector
    F2: C2 vector and two-form ghosts
    F3: C3 bosons plus C2 spinor ghost
    F4: C3 fermions
    F5: C4 fermionic antifields
    F6: C4 bosonic antifields plus C5 spinor-ghost antifield
    F7: C5 vector/two-form-ghost antifields
    F8: C6 vector
    F9: C7 scalar.

In these positions D(lambda,0) has exactly the previously certified
pure-spinor resolution maps, up to the following nonzero rational block
rescalings. Let E_i denote the matrices of that resolution and let T_i
be scalar on each indicated block. Set

    t0=1,
    t1=-47520 t0,
    t2=-4320 t1,
    t3B=-432 t2, t3E=t2,
    t4=-t3B,
    t5=-432 t4,
    t6B=t5, t6E=432 t5,
    t7=-432 t5,
    t8=-4320 t7,
    t9=-47520 t8.

Then direct substitution of each arrow's scalar factor gives

    D_i(lambda,0)=T_(i-1) E_i(lambda) T_i^(-1).

For example, the F3 blocks of D are[-HB/432,Qg], while its F4 blocks are
[-Qf_BF;-HF/432]. The mixed-block ratios above reproduce both signs and
both relative factors. At the dual F6/F7 blocks they do so again.
The large products in the t_i are only formal nonzero rational basis
scales; no claim is made that all fit a signed64 export.

Consequently D(lambda,0) is a free resolution of the gravitational-spinor
coordinate ring, using the completeness premise explicitly bound in
pure_spinor_explicit_resolution_v1. This comparison preserves the full
zero-momentum object. It does not discard the terminal momentum-supported
cohomology of the original component equation complex.

## What is established, and what remains

Established: an explicit1386-component polynomial curved lift, terminating
at quadratic charge order, whose zero-momentum specialization is the
certified gravitational-spinor resolution. The binary, cubic and quartic
identities are complete for this finite operator D.

Still separate:

- joining physical BV parity, cyclic pairing and formal momentum reversal;
- an explicit spacetime-dependent comparison with the pure-spinor
  superfield differential lambda D on its full source complex;
- Gates's ordinary scalar-U reduction and finite off-shell auxiliaries;
- any new nonlinear interaction or extension beyond known supergravity.

The earlier fixed on-shell resolution needed higher transferred maps A3
and A4. That is a different complex. A shorter coherent action on this
larger component/gauge/equation complex does not contradict that result.
