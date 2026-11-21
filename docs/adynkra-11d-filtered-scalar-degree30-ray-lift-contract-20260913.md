# Degree-30 filtered scalar: a one-term graviton repair test

Let A=Omega/256, B=product_(m=1,3,5,7)(q^2-m^2 s), and
M_plus/minus=q(q^2-4s)(q^2-16s)(q^2-36s)[4095A +/-8B].
On the certified ray p=t e0, s=t^2. At t=1 the prefactor removes
every even q except +/-8; both A and B vanish on odd q. Verify this
on every stored matrix coefficient rather than assuming support.

The remaining right-multiplication test in the input-major regular
Clifford realization is (H+x Top)(A +/-3960 I)=0 in both extreme
output columns, for all 65536 input rows. Test descendants 0,5,10.
For the two nonzero-weight descendants set x=0. For descendant 10,
use the actual H[-8,+8] entry to determine each branch's x.
Top is the PBW image of Theta32. Compare its parity formula against
independent sequential paired antisymmetrization for all 65536 states.
The paired-to-ascending permutation has 120 inversions, hence sign +1.

The proposed ray field is h+t^8 x Theta32. Combined degree theta minus
twice momentum is 16 for both terms. Every output theta degree therefore
has a unique momentum power after this homogeneous degree-30 operator.
A complete t=1 coefficient identity lifts to an identity on this entire
formal ray. This is not extrapolation from unrelated momentum samples.
No global Lorentz-covariant lift or irreducibility follows without further proof.

Numerical work is on GPU. Host work reads, compiles, transfers and hashes.
No full matrix multiplication is repeated: certified H and Y=H A are reused.
Check all 2*65536 rows/columns per descendant. Actual repair +1 controls
must produce nonzero residuals. A diagnostic pass does not require that
the proposed repairs succeed; that outcome is a separate report field.
H and repair are bounded by 10^9, Y by 9*10^14, A by 3960. Each new
residual fits signed 64-bit with ample margin. No large prefactor times
large matrix product is formed; zero-support factors are tested separately.
