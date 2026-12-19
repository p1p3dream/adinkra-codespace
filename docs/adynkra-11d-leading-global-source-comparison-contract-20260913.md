# Leading global physical-shape comparison contract

This is a p=0 local polynomial comparison, with no inverse lambda or momentum.
It uses the physical Clifford convention and U_shape=A1-B from the earlier
point comparison. It does not yet certify the printed source's index/phase
translation. Input W splits into a gamma trace 32 and gamma-traceless 320.

The fixed finite inclusion circuit obeys

  105 Phi = -4 A B C BF(theta) - A B Qg(theta) H4,

where A=-H3raw/47520, B=-H2raw/4320, C=-HBraw/(72 or 54)
and H4=HFraw/27. All divisions are checked entrywise on the GPU; A,B have
absolute entries at most 1, C,H4 at most 4 and BF at most 2. Qg uses lower
vector gamma rows and negative lower two-form gamma rows. Products have
four ordered odd theta factors. Coefficients sum unique lambda permutations
and signed theta permutations, never treating theta as commuting.
The bound 144*11*66*(4*231*4*2+4) per coefficient is below 1e9,
so raw accumulation fits i64 with a large margin.

U_shape is evaluated independently as
 A1=sum_(r,c) eta_r eta_c (lambda Gamma^r theta)(lambda Gamma^mu theta)
       (lambda Gamma^(rc) theta)(theta Gamma^c psi_mu),
 B=2 sum_(a<b) eta_a eta_b (lambda Gamma^a theta)(lambda Gamma^b theta)
       (lambda Gamma^mu theta)(theta Gamma^(ab) psi_mu).
The two integral columns are 11 U_shape P_32 and 11 U_shape P_320,
where P_32=(Gamma_lower Gamma_upper)/11 and P_320=1-P_32.
The coefficient evaluator uses the verified transpose identity Gamma^T=eta Gamma.

Solve 45 coefficient equations with 40 unknowns: 19 quotient gauge basis
vectors, 19 ideal target basis vectors, and two input-sector normalizations.
The right side is 105 Phi. The expected coefficient rank is 35, leaving
five gauge redundancies. Solve over three independently checked primes,
require consistent systems and matching pivot columns, set free variables
zero and reconstruct small rational coefficients by CRT and Euclidean
rational reconstruction. Failure is a result, not permission to alter the
source formula or drop residuals.

For exact rational verification let A be the integer augmented matrix and
x_j=n_j/d_j. A common-denominator row numerator is bounded in absolute value
by maxabs(A)*(1+sum abs(n_j))*product d_j. Use a conservative bit bound and
enough distinct primes larger than 2^15, excluding denominator divisors,
that their product exceeds twice this bound. Zero row residuals modulo all
these primes then imply exact zero over Q. The arithmetic, prime checks,
CRT, reconstruction and residual products are all device operations.
Also verify the reconstructed equality at all 1024 measurement rows modulo
65521 and detect a changed right-side coefficient.

The 45 target pivot measurements are injective on the complete 45-dimensional
covariant ambient space over Q. Therefore exact rational equality on those
rows, together with the covariance of every constructed tensor, implies a
global leading polynomial identity. Additional sample rows are diagnostics,
not the reason the result is global. If the two solution coefficients are
c_32,c_320, physical input normalizations are 11*c/105 and the gauge and
ideal coefficients are divided by 105.

A successful result certifies a leading physical-shape gauge comparison only.
It does not settle printed source conventions, higher momentum, interactions,
scalar-U decomposition, off-shell closure or irreducibility.
