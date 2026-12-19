# Input-major Clifford storage and the exported kernel

This note clarifies matrix orientation in the immutable PBW and exact
kernel receipts. No old payload, producer or seal is replaced.

The PBW payload stores A[input, output]. If O denotes the conventional
column-action matrix of Omega, then A=O^T. The exported integer null
vectors N satisfy A N=0. Thus their direct interpretation is the kernel
in the transposed realization, not the original column-action basis.
The exact rank 23276 and nullity 42260 are unchanged by transposition.

An explicit signed particle-hole involution resolves the convention:

  J|u> = (-1)^popcount(u & 0xaaaa) |u xor 0xffff>.

The new GPU producer exports this signed permutation in the bound sorted
Fock ordering and verifies J^2=1. It tests d_a J=J d_a^T for every one of
32 generators on all 65536 states, and tests the entire PBW matrix identity

  A[i,j] = s_i s_j A[Jj,Ji].

Consequently O J=J A, so the complete original column-action kernel is
J N. The old integer null vectors remain valid certificates after this
explicit basis conversion; no rational reconstruction is repeated.

The same involution reverses q: q J=-J q. The q-support certificate for
N therefore transfers to JN with eigenvalues negated. The recorded
multiplicities are symmetric under that negation. More importantly, the
even annihilator R(q)=product_(m in {1,2,3,4,5,7})(q^2-m^2) satisfies
R(q) JN=J R(q) N=0. It thus applies to the original column-action kernel
and, column by column, to the full regular Clifford kernel.

This is a convention join, not an additional irreducibility result.
