# Frozen actual-source support screen for the Weyl54 row quotient

## Retained observation and category

Use E = full linearized Weyl curvature composed with the invariant-dual
primitive theta16 graviton extraction. No mass-shell or Euler equation is
imposed. The norm certificate fixes r54=h0^T/N, N=1432569600, in the bound
Cartan source convention. On a nonnull unit ray the Weyl symbol is nonzero
on the54 transverse traceless summand and kills the10+1 summands. For example
its longitudinal-transverse curvature component is a nonzero multiple of
h_ij for transverse traceless h. Thus r54 belongs to the Weyl observation
row span at this ray, up to a nonzero scalar. The full covariant E, not one
isolated noncovariant row, defines the proposed G_E.

The test concerns C_plus/minus = ker M_plus/minus intersect ker N_constraint,
using the exact existing polynomial sources. It asks only whether the
generic row-generated quotient observes inequivalent multiplicity types.
It does not declare G_E to be the physical gauge submodule. A longitudinal
metric lift can have observable Q descendants even when E kills the lift.

## Inverse-dual Clifford bridge and normalization

The saved GRAVPBW1 H0 is the unnormalized Phi(h0) SOURCE matrix, stored
input-major: H[ui,vi] = Phi(h0)_(vi,ui). Its first matrix was copied unchanged
from the bound OMGHRAW1 producer; only the eight later correction matrices
were gcd-normalized. This gate binds both that original raw payload and the
GRAVPBW1 validation. Do not silently replace H0 by a normalized correction.

Let N_F=65536. For a degree-k exterior row r, the Clifford trace identity gives

    F_r = (-1)^(k(k-1)/2) Phi((exterior^k M)r) / N_F,
    r(u) = trace(F_r Phi(u)).

At degree16 the reversal sign is positive. The one-pair inverse yields

    2 F_local = r0 I + 2m ra Ann + rb Cre + m rab(2N_local-I).

Check its trace pairing against all four local basis matrices and the local
transpose scaling. Since h0 has doubled first weight4 on every monomial,
the16-fold graded tensor product gives

    F_(h0^T) = Phi(h0)^T /4096,
    F_(r54) = Phi(h0)^T /(4096 N).

The tensor-product proof uses the same Koszul convention as the existing
bridge, not an arbitrary raw transpose assumption. Check the actual local
Q rule Q_a X = -alpha(X)d_a; the grading automorphism is essential. The
existing constant physical basis changes and Gaussian normalized source
dilation preserve the declared theta16 row. No new physical factor is inserted.

## Actual restriction: which index belongs to the source kernel

In ordinary matrix notation D constraints act on the LEFT of X=Phi(u), so
C consists of matrices whose output columns lie in the multiplicity kernel K.
For the matrix unit X_(vi,ui)=1,

    r54(Phi inverse(X)) = H[ui,vi] /(4096 N).

It is therefore OUTPUT vi of the saved input-major H, not INPUT ui, whose
charge must be restricted to K. Both whole |q|6 and |q|4 sectors lie in the
exact kernels of M_plus, M_minus and N_constraint. M has its entire support
in the two trivial |q|8 states; the additional constraint is supported only
in the two672 modules at |q|3. These complete support statements are inherited
from the bound prior certificates. Merely evaluating one polynomial prefactor
without its required commutation/support premise would not suffice.

Consequently each selected matrix unit with |q(states[vi])|4 or6 is an ACTUAL
constrained-source state, not an ambient state. No full source-kernel basis is
needed. The complete Fock inventory proves no irreducible type is shared
between different absolute-charge shells, including all repeated copies.
Two nonzero observed cells in these different shells therefore prove two
inequivalent multiplicity supports in the row-generated quotient. This is a
new observation-on-source test, not a replay of the old direct-embedding minors.

## GPU acceptance

1. Bind the old payloads, source producers, exact source-kernel proofs, full
   Fock inventory and normalized r54 receipt. Verify the65536 Fock-state
   permutation and all h0 mask weights; independently recompute its norm.
2. Check256 local inverse-dual pairings and512 local Q parity identities.
3. Scan the saved1330520 H0 cells, retaining OUTPUT shells6 and4. Record the
   first nonzero cell in each and count all observed cells. Verify all odd
   input/output cells remain zero, rather than suggesting an odd-sector scan.
4. Independently quantize the RAW h0 row using PBW(D), in the reverse matrix
   direction. For each selected cell require its exact sum to equal16H0.
   Assemble by independent packed and sequential rules. Delete one nonzero
   fixture term and verify the changed sum by a second complete gather.
5. Run memcheck, synccheck, normal and replay under the shared GPU lock.
   Reports and payloads must agree byte-for-byte. All error counters zero.

The raw h0 coefficients are bounded by1320, and each PBW term by2^16. Thus
353120*1320*2^16 bounds every exact selected-cell sum well below signed i64.
Norm accumulation is also safely bounded. No modular inference is used.
Host operations are limited to file I/O, compilation, orchestration and hashes.

Positive support in both shells rejects GENERIC SIMPLICITY for this specified
observation quotient. It does not compute the full quotient rank, decide
local indecomposability, establish physical gauge descent, or construct an
off-shell supergravity action. A missing support witness is a failed bounded
screen, not an invitation to expand the full2^32-word observation matrix.
