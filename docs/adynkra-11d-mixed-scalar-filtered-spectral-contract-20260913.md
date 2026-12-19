# A targeted filtered mixed candidate, not another pure-family retry

The degree-16 mixed-family obstruction uses incompatible q=0 and q=8
supports. For the forced extreme normalization, the analogous squared
values in q^2 sectors 0,4,16,36,64 can all be computed exactly. Check them
before designing a filter; no numerical eigenvalue fit is needed.

Let A=Omega/256 and B(q,s)=product_(m=1,3,5,7)(q^2-m^2 s). Consider

 M_plus/minus = q(q^2-4s)(q^2-16s) [4095 A +/- 8 B(q,s)].

These are homogeneous spinor-derivative degree-26 local scalar operators.
Their prefactor removes precisely the central and +/-2,+/-4 sectors that
have nonintegral forced squared values under the extreme normalization.
This is not a minimality claim over all possible scalar constraints.

Odd-q sectors vanish already because A and B both vanish there. The only
remaining active sectors are +/-6 and +/-8. Verify the complete A^2
restriction: 264^2 times identity at +/-6 and 3960^2 at +/-8. Together with
{q,A}=0 and equal opposite-q dimensions, this would give each filtered
operator rank 121 and nullity 65415 on the minimal Clifford module.
The corresponding kernel has nonzero projection to every squared-q sector,
so the previous missing-sector obstruction would no longer apply.

Require an actual changed-matrix control on the square identity. Keep
all integer bounds, source matrix orientation and normalization explicit.
A pass gives a nonzero mixed constraint with a known generic kernel. It
does not prove any regular graviton lift, field-content selection, gauge
quotient, off-shell formulation or irreducibility. The next useful test
would be the finite filtered graviton continuation problem, not another
unrestricted generic-rank scan.
