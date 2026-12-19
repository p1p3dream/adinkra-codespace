# Exterior theta algebra and the regular Clifford module

## Fixed non-null convention

At p=e0 use M=C Gamma0, with M_(a,31-a)=m_a=-c_a chi_a. The symmetric
matrix M is invertible and its inverse has the same complementary entries.
Let Cl(M) have generators d_a satisfying {d_a,d_b}=2M_ab. Define
E_a=sum_b(M^-1)_ab d_b. Then {d_a,E_b}=2delta_ab.

There is a vector-space isomorphism

  Phi: Exterior(theta) -> Cl(M),
  Phi(theta_a1 ... theta_ak)=PBW(E_a1 ... E_ak).

The standard Clifford multiplication identity, obtained by moving d_a
through the antisymmetrization, gives

  Phi((partial_theta_a+sum_b M_ab theta_b)u)=d_a Phi(u).

It follows that any polynomial in the actual D operators acts by left
Clifford multiplication under Phi, including the invariant degree16
operator constructed here. No arbitrary identification of theta and d
array indices is allowed: the inverse M is essential.

## Exact local matrices and the tensor-product proof

For each complementary pair (a,b=31-a), a two-state Fock representation is
 d_a=2m_a annihilation, d_b=creation. In that factor,

  Phi(1)=I,
  Phi(theta_a)=m_a creation,
  Phi(theta_b)=2 annihilation,
  Phi(theta_a theta_b)=m_a(2N-1).

These four matrices span Mat_2. A rational inverse has a common factor2:
for a matrix X the twice-recovered coefficients are
 tr(X), 2m_a X_10, X_01, m_a(X_11-X_00).

All16 pair identities are checked directly by the GPU producer, including
the generator action and this inverse. Distinct pairs have zero cross
Clifford pairing and their odd generators anticommute. Consequently the
full exterior algebra and Clifford algebra are the graded tensor products
of these factors, with precisely the Koszul reordering signs already used
by the PBW matrix producer. The local intertwining identity and inverse
therefore extend to all2^32 exterior coordinates without enumerating them.
The tensor product of the16 Fock factors has dimension65536, and its full
matrix algebra has dimension2^32. The pairwise matrix-algebra isomorphisms
prove the full representation is faithful and identify the regular module.

## Quadratic normalization benchmark

The pairwise q action is chi_a(1-2N_a)/2. Summing pairs gives
q=-sum_a chi_a N_a since sum_a chi_a=0. The local bridge must reproduce
exactly the already established exterior formula

  q=(Lambda-Z+L)/2

at t=1. The producer compares twice these operators, avoiding fractions,
and checks all65536 Fock eigenvalues. Their multiplicities must be
binomial(16,8+r) for eigenvalue r=-8,...,8, including kernel dimension12870.
These are convention checks, not a new irreducibility result.

## Use and limitations

On a homogeneous degree16 theta fixture, Phi reverses each spinor index
s to31-s and multiplies by the corresponding m_s. Reversing the16 resulting
indices has sign(-1)^120=+1. The remaining PBW contractions still have to
be included by the paired quantization rule. This specifies the map to use
for a graviton fixture before applying the bound scalar matrix.

The exact kernel in the minimal Fock module controls columns of matrices
in the regular realization. It must not be relabeled the full exterior
kernel dimension. More importantly, a regular matrix kernel is not the
filtered kernel required by an undressed leading graviton. The finite
h+tU18+...+t^8U32 continuation system remains a separate calculation.
