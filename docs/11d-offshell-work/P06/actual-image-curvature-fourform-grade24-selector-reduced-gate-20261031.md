# Grade-24 physical four-form: reduced intrinsic selector gate

Let (T:Lambda^4V\to C_\sigma) be the unique sealed homogeneous grade-24
source map. The old physical curvature module is
(G_4=\operatorname{im}(P_G)\subset\Lambda^4V), where
(P_G=\epsilon\iota). The restriction (T|_{G_4}) is polynomial and
well-defined. In old parameter coordinates it is (T P_G), of source
grade 20. At (p=v_1), (P_G(2w_1\wedge B)=v_1\wedge B) for
(B=v_2\wedge v_3\wedge v_4). Its exact scalar Morita coefficient is a
unit in the intrinsic constrained image fiber, so the restriction is
injective on the irreducible physical Spin(9) (84) at this null frame.
This does not by itself put the full image in the physical selector kernel.

## Three split-frame weights, not a full Smith form

Set (p(s)=v_1+s w_1), (s=p^2=t^2), and (T_N=t^N), where (N) is
radical PBW degree. For the normalized image operator,

\[
 F(s)=t^{16}T_N^{-1}F(1)T_N.
\]

The complete source (b(s)) has powers (s^0,s^1,s^2), with radical
degree sets respectively ({3}), ({1,3,5}), and
({1,3}). Group its terms by (h=2j+N). Only
(h=3,5,7) occur. The exact sparse payload
[`actual-image-curvature-fourform-grade24-selector-weight-preflight.bin`](actual-image-curvature-fourform-grade24-selector-weight-preflight.bin)
contains the three (B_h), with 378, 184, and 378 terms. Its receipt
binds the gamma input and checks a source mutation.

For an actual radical charge
(R(s)=tT_N^{-1}R(1)T_N), write
(z_h=R(1)F(1)B_h). Vanishing of the class in the **full** image fiber
is equivalent to finding, for each (h), a regular source
(C_{h-1}) supported at radical degrees (0,2,\ldots,h-1) with

\[
 F(1)C_{h-1}=z_h.
\]

The matching (s)-order is (j=(h-1-N)/2). For the **constrained**
image fiber these preimages must in addition belong to the transported
(C_\sigma) lattice. An unrestricted preimage is not sufficient.

## Exact full-image radical preimage

The auxiliary (\mathfrak{sl}_2) has (|q|\le8); (F(1)) has both left
and right support on (q^2=36). Therefore only auxiliary spins
(j=6,7,8) occur in its image, for any Spin(9) target type. Let (D_2)
project to radical degree two and (\Pi_j) to Casimir
(K=j(j+1)) within the high-(q) envelope. Exact normalized
(N=2\leftrightarrow q=\pm6) overlap calculations give

\[
 \alpha_6=1/2048,\qquad \alpha_7=9/512,\qquad \alpha_8=1/8.
\]

The first two are in the outgoing-socle proof. For (j=8), the
coefficient of (x^{14}y^2) in
((x+y)^2(x-y)^{14}) is (91-28+1=64). Normalizing by (2^8)
gives amplitude (1/4) at each of (q=\pm6), hence
(\alpha_8=2(1/4)^2=1/8). All three numbers are nonzero and act
identically on every multiplicity copy. Consequently, for any even
(z\in\operatorname{im}F(1)),

\[
 b_2=D_2\bigl(2048\Pi_6+(512/9)\Pi_7+8\Pi_8\bigr)z
 \quad\text{satisfies}\quad F(1)b_2=z.
\]

Applying this to each (z_h) proves the exact identity

\[
 R(s)F(s)b(s)=sF(s)\bigl(b_{2,3}+s b_{2,5}+s^2 b_{2,7}\bigr).
\]

Thus radical charges kill the grade-24 class in the **full** intrinsic
image fiber. This does **not** yet prove they kill it in
(I_\sigma/sI_\sigma): the displayed (b_{2,h}) have not been shown to
lie in the constrained source. The existing integral equality covers
Morita types (1,16,9), not all the (128,432,768) channels in
(84\otimes16=16+128+432+768).

## Null rotations and remaining selector work

At (p=k+(s/2)n), put (a=k-(s/2)n) and let
(J_i=a\wedge e_i) be a raw null rotation. It fixes (p). On
(G=p\wedge e_i\wedge e_j\wedge e_l),

\[
 J_iG=p\wedge a\wedge e_j\wedge e_l
     =-s,k\wedge n\wedge e_j\wedge e_l.
\]

Lorentz covariance of (T) and (F) therefore puts raw (J_i) of
the image in (sI_\sigma); covariance gives all nine (i).
The corrected null rotation equals the raw one on a physical active
orbit only after constrained radical annihilation is proved.

The next bounded computation is not a full (7{,}864{,}320)-coordinate
Smith form. For (h=3,5,7), compute the three explicit (b_{2,h}) and
their (M_\sigma,N_{\rm old}) residuals in the (128,432,768)
Spin(9) targets. If a residual survives, seek a same-image correction
in (\ker F(1)) within the indicated (N=0,2,4,6) source degrees.
A failed full-image preimage would exclude the selector; a constrained
preimage in all target channels, together with a complete compensated
Spin(9) type-1 test, would establish physical selector membership.

Receipts: [`selector-weight-preflight`](actual-image-curvature-fourform-grade24-selector-weight-preflight.json),
[`full-image-radical-preimage`](actual-image-curvature-fourform-grade24-full-image-radical-preimage.json),
and [`relation-independent-audit`](actual-image-curvature-fourform-grade24-relation-independent-audit.json).
