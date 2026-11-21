# Exact pure-scale curvature on cubic origin bases, including all PBW mixing

20 November 2026. The full pure-scale operator test is now classified on every full-catalecticant graded cubic origin quotient. With ordinary Euler, the unchanged matter descendant and the first uncurled metric law, **every parity-preserving pure scale has zero curvature**, even when it mixes PBW degrees. If both scale parities are admitted, the exceptional cubic family has exactly **3,840** four-form operator directions, with zero Rarita and Riemann curvature. All other such cubic bases give zero curvature. This statement has zero frame throughout.

## Work in the only possible exceptional cubic profile

The [conformal-profile theorem](physical-fk-frozen-cubic-conformal-profile-20261120.md) already rules out pure-scale curvature unless the cubic admits a nonzero quadratic conformal gradient. Such a profile is nonnull and unique. After a scalar extension, orthogonal transport and the common scaling of the cubic, take the verified normal form
\[
 c_{000}=c_{0ii}=1\quad (i>0),\qquad
 p_i p_j=\sum_k c_{ijk}v_k,\qquad
 p_i v_j=\delta_{ij}u .
\]
Symmetric permutations of \(c\) are understood. The unique conformal profile is \(v_0\), and \(p_i v_0=\delta_{i0}u\). For the degree-two momentum part of an actual metric gradient, set \(C_k=(c_{abk})_{a,b}\). The coefficient of \(v_k\) is \(C_kX+X^{\mathsf T}C_k\) for the linear momentum parameter \(X\). In this normal form,
\[
 C_0=I,\qquad C_k=E_{0k}+E_{k0}\quad(k>0).
\]

Ordinary Einstein forces \(\mathfrak m^2s=0\), so a scale has only momentum degrees two and three. Only the degree-two band contributes to a curl, and only by the leading exterior product, since every normal-order contraction raises momentum. At degree two, the first uncurled metric equation is thus an ordinary metric-gradient identity with two terms: a conformal metric derivative adds one exterior label to \(s\), and the strict gravitino readout adds three. The derivative shifts here come from the literal scale plan.

## A metric-gradient test isolates the preceding gravitino term

Suppose the input to the preceding strict gravitino band already has only the profile \(v_0\). Its Rarita curl has effective nonnull momentum \(e^0\). The ordinary Euler map is injective on these closed curls, so that curl is zero. The strict gravitino at momentum degree two must then be longitudinal in the effective direction: \(\psi_b=v_0\delta_{b0}\chi\), where \(\chi\) stands for arbitrary spinor and PBW coefficients.

At the next exterior degree, after removing the invertible charge pairing and normalizing the nonzero constant terms, the first uncurled metric equation has coefficient matrices
\[
 \begin{aligned}
 C_kX+X^{\mathsf T}C_k&=g\,U_k &&(k>0),\\
 C_0X+X^{\mathsf T}C_0&=g\,U_0+
           \kappa(\Gamma_a\delta_{b0}+\Gamma_b\delta_{a0})\chi ,
 \end{aligned}
\]
where \(U_k\) is the coefficient of the metric derivative in slot \(v_k\). For every spatial \(k\), a diagonal index different from \(0,k\) gives \(U_k=0\). Now \(C_kX+X^{\mathsf T}C_k=0\) for every \(k>0\), whose exact kernel is the line \(X=x\,\mathrm{diag}(1,-1,\ldots,-1)\). This can be read from the \(00,kk,0j\) and \(0k\) entries. Its \(C_0\) response is pure conformal. Taking the \(0i\) off-diagonal entries in the second equation then gives \(\Gamma_i\chi=0\), hence \(\chi=0\). This establishes both that \(D s\) at the current exterior degree has no spatial profile and that the preceding strict degree-two gravitino is zero.

## Induction through all PBW grades

At exterior degree \(d+1\) of the metric equation the only previous strict gravitino input has scale degree \(d-2\). Start with zero preceding input in degrees zero and one. Apply the preceding test successively to \(d=0,\ldots,31\). The common exterior annihilator is degree 32, so whenever all \(D_a s_d\) have no spatial profile and \(d<32\), \(s_d\) has no spatial profile either. This closes the induction even for inhomogeneous scale rows and leaves only the degree-32 scale band unconstrained by this argument. That band cannot contribute to a matter curl. Any strict gravitino at momentum degree two coming from degree \(d\le29\) is eliminated two steps later; those from \(d\ge30\) require at least 33 exterior labels and already vanish. The remaining momentum-degree-three gravitino is in the socle and has zero curl.

The unchanged descendant now says \(D_\alpha G_4=0\) for every charge. On the cubic socle these charges act by pure exterior insertion, so \(G_4\) is top exterior. A parity-preserving scalar multiplier followed by the odd scalar source map gives an odd scale row. Its four-form is odd, since the strict scalar potential is even in the charges. It cannot be top exterior. This excludes **all** its PBW mixtures.

Without that parity restriction, only a scale row of degree 30 with the profile \(v_0\) can contribute to the top four-form. Its possible target has dimension \(120\cdot32=3,840\), because \(p_av_0=\delta_{a0}u\) and the resulting four-form is an effective \(e^0\) curl. The [previous degree-29 scalar multipliers composed with the scalar map](physical-fk-corrected-77-origin-scale-boundaries-20261120.md) already attain that entire dimension and satisfy all the actual uncurled gauge-image relations. Thus the upper bound is sharp for the complete, unrestricted pure-scale comparison.

The [independent replay](../scripts/fk/seal_frozen_cubic_scale_parity_complete.py) verifies the spatial cubic gradient matrix has exact rank 120 of 121 and identifies its kernel. It also checks the zero diagonal rows, the effective nonnull Rarita input, all decisive off-diagonal Clifford inverses and the PBW induction schedule. [Receipt](../results/fk_eq40_20261031/physical-fk-frozen-cubic-scale-parity-complete-20261120/sealed.json).

This completes the pure-scale curvature question on the stated cubic origin quotients. It does not classify mixed frame-and-scale curvature or construct the missing independent frozen gauge lift \(K\).

The [mixed fixed-77 continuation](physical-fk-corrected-77-mixed-cubic-origin-20261120.md) shows that allowing all frame columns gives exactly the same curvature image on these cubic bases when the reverse uncurled law is also imposed.
