# Exact cubic charge reconstruction under the finite spin subgroup

## Scope

This certificate concerns a basis of cubic coefficient tensors equivariant
under the pinned finite spin subgroup. It does not construct A3 or A4,
assert full Lorentz equivariance of an arbitrary member of that basis,
or establish off-shell completion or unrestricted irreducibility.
Quartic data are unsigned orbit inventory only.

The input Clifford rotations and charge conjugation matrix are the actual
FERMRES1 and H1760MJ1 exports. Suite77 checks multiplication of every pair
of Clifford words, their signs and action on all32 spinor columns. The
incoming80-suite index binds that proof and its receipts. This certificate
checks the additional action and stabilizer identities used here.

## Finite action and conventions

Let S_A be the ordered lower-index Clifford word with mask A. The device
checks S_A e_i=s_A(i)e_(i xor rho(A)) for all2048 masks and32 columns.
It checks C is a skew signed permutation with shift kappa. The1024 even
masks contain32 zero-shift words and representatives of all32 shifts.
For every even A and every matrix entry it checks

    S_A^t C S_A = eta_A C,  eta_A=(-1)^(A contains the time axis).

Over Q(i), choose c_A with c_A^2=eta_A. The matrices c_A S_A represent
spin lifts of diagonal orthogonal sign changes. Their central signs cause
no extra cubic constraints below, because the total spinor degree is even.
For a tensor component with index mask K the sign character is
chi_A(K)=(-1)^popcount(A intersect K).

For the rotated fermion coordinate y_I=S_I^-1 psi_I, the tensor character
chi_A(I) cancels the Clifford conjugation character. Thus y_I transforms
as c_A S_A y_I independently of I. This explains why K below does not
contain the rotated fermion form index.

There are two cubic coefficient types:

* F-to-G row tensors, with K the target G mask:
  T(S_A xi,S_A y)=chi_A(K) T(xi,y).
* W-to-F column tensors, with K the XOR of the source double-form masks:
  T(S_A xi)=eta_A chi_A(K) S_A T(xi).

The first equation has no eta because c_A^4=1. The second has eta from
c_A/c_A^3. These equations are constraints of a finite subgroup, not a
replacement for the full Lorentz intertwining equations.

## Complete cubic reconstruction

Use ordinary commuting monomials xi_a xi_b xi_c with a<=b<=c, without
factorial rescaling. There are5984. Common XOR translation of all three
indices has no nonidentity stabilizer: a nonzero translation has only
orbits of size2 on indices, whereas a preserved multiset has odd size3.
Hence each monomial orbit has32 elements, and there are187 orbits.
The device independently enumerates all monomials, canonical triples,
translations, orbit lengths and orbit identifiers.

For kind0 (row) and kind1 (column), the only permitted spinor index is

    beta=a xor b xor c xor rho(K) xor (kind1 ? kappa : 0).

This is not an assumed ansatz: for every kind, K, canonical triple and
all32 candidate spinor indices, the device imposes all32 diagonal-word
constraints and checks that exactly the displayed index is allowed.
There are24510464 candidate-spinor checks.

For a canonical triple and an even word A translating it to a desired
triple, the coefficient transport sign is

    chi_A(K) (kind1 ? eta_A : 1)
       s_A(a) s_A(b) s_A(c) s_A(beta).

The exported table uses one fixed representative of each shift. For
all1024 even words, all2048 K, both kinds and every canonical triple,
the device checks this table agrees with that word's actual sign.
There are784334848 covariance checks. In particular this includes every
stabilizer and every alternative representative of the same shift.
Together with the previously checked group law, the table gives a
well-defined equivariant reconstruction on each entire orbit. There is
one free coefficient per orbit for each fixed K and coefficient type.
No evaluation at sampled charge vectors is used.

Before using this compression for an actual A3 residual, its component
conventions and transformation law must be joined to these two tensor
types. That join and the actual A3 residual coefficients are not outputs
of this certificate. Additional Lorentz or source-projection conditions
can further restrict this finite-group coefficient space.

## Quartic boundary

The device enumerates52360 quartic monomials and1768 common-XOR orbits.
It checks full orbit sizes. The total-index-XOR0 slice has187 orbits and
each nonzero XOR slice has51. Stabilizers are nontrivial for some quartic
orbits. Signed transport, permitted tensor characters, stabilizer
constraints and A4 coefficients are NOT certified here.

## Arithmetic, concurrency and replay

All mathematical enumeration, sign arithmetic, constraints and exported
coefficient tables are computed on the GPU. Values are indices, signs,
and bounded counts. There are no floating-point coefficient operations.
Host work handles input/output, launching, compilation and hashes.

Every kernel is checked to use zero shared memory. Arrays have unique
writers except explicit atomic orbit-size and statistics counters.
The orbit identifier pass reads only canonical identifiers that this
pass never writes. Input permutation ranges and representative counts
are gated before dependent launches. Sanitizers cover the entire program;
all four mode reports and binary payloads must be byte-identical.

CHGORBT1 exports Stats, kappa, all word shifts, chosen shift words, even
and diagonal words, cubic monomials/canonical indices/shifts/orbit IDs,
187 canonical indices, the signed table[2,2048,5984], then quartic codes,
canonical indices, lengths,1768 representatives and32 XOR-slice counts.
The table is indexed by kind, K and full monomial index.
