# Frozen20-channel necessary mixed-fermion equation

September 13, 2026. Continue the canonical same-weight fermion and bosonic
copy audit. The sole target equation is

L_alpha V_beta + L_beta V_alpha = 2B_alpha,beta(p) I_F0

on the full320-dimensional gravitino gauge quotient, not on its Euler
kernel or the Lorentz gamma-traceless320. L is the frozen793 seed injection.
V is required to have exactly one momentum derivative, to be Lorentz
covariant, and to annihilate ordinary gravitino gauge p_i epsilon.

Use C_ij=p_i psi_j-p_j psi_i. At p=(1,0,...,0), canonical psi0=0 gives
C_0j=psi_j and C_j0=-psi_j. For an output p-form I, the candidate channels
are the fully antisymmetric gamma contractions of ranks p-2,p,p+2:

1. Gamma_(p-2) wedge C, absent for p<2;
2. antisym_I sum_(a in I,c) Gamma_(I without a)^c C_ca,
   absent for p=0;
3. sum_(c<d) Gamma_I^(cd) C_cd.

All gamma products here mean fully antisymmetric index products, not
ordinary products retaining contraction terms. Output form indices are
lower, contracted gamma indices upper. The implementation records each
permutation sign and uses the pinned charge pairing. At timelike momentum
only C_0j survives, so all nonzero gamma ranks are assembled directly as
signed distinct-index words. The rank6 word for p=4 is retained explicitly;
its11D Clifford dual is already in the complete gamma basis.

Counts per p=0,1,2,3,4 are1,2,3,3,3. The frozen seed multiplicities give
1+2*2+2*3+2*3+3=20 channels. We test this explicit20-channel span first.
No independence or broader completeness conclusion is assumed before
checking its actual matrices. Gauge invariance of every candidate follows
from its curl factorization, not merely a timelike fit.

The producer constructs every ordered-charge matrix entry. A three-prime
sample RREF identifies candidate solutions or coefficient relations, but
sampled ranks alone are not an exclusion theorem. Reconstructed rational
column relations must vanish on the entire matrix. Their distinct free
coordinates give an exact characteristic-zero rank upper bound. An
exported nonzero modular augmented minor then proves inconsistency if
its rank is larger. A positive candidate must instead pass the complete
exact rational identity against translation. No rank loss at one prime
is used as a characteristic-zero upper bound.

Arithmetic uses bounded exact integer Tensor Core products and independent
int64 sampled dots, with full int64 relation/candidate residuals. At most
four complete residual vectors are stored at a time. GPU arithmetic is
separate from host compilation, input parsing, serialization and hashing.

A solution would close the remaining necessary fermionic blocks of this
one copy/Z step. It would not fix the still nonzero bosonic blocks; the
XX rank deficit already requires further fermionic intermediates. No
ordinary-scalar embedding, auxiliary elimination, or off-shell completion
is claimed by this bounded equation.
