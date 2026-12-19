# Typed source gamma dictionary

This addresses a specific convention gate, not a full source-field phase join.
Source definitions are Appendix A and the ancillary superfields.txt of
[Ben-Shahar and Guillen](https://arxiv.org/pdf/2305.19898). Use the consistently
rotated charge matrix and exact B=T/4 already bound by the Clifford join.

Write J for the source upper charge, C_lower=-J, and gamma_lower=i S.
Raising both indices gives gamma_upper=-i J S J. An n-form alternating
product starts with the lower matrix and alternates lower and upper.
The producer forms these products directly from the stored source matrices,
not from the physical gamma-word output of another join.

Two typed uses are checked separately:

1. Ancillary-style bilinear: for even n append C_lower on the right;
   for odd n the alternating product already has two lower indices.
   This explicitly chosen ordinary-matrix operation transports as
   -C Gamma_[n] for even n, and -i C Gamma_[n] for odd n.
2. Free upper output from a left upper theta: for odd n raise the rightmost
   index with J, including its transpose sign, so append -J; for even n
   the alternating product is already lower-upper. Transpose this matrix
   when representing theta^alpha A_alpha^beta as an output column.
   Let sigma_n be the symmetry of C Gamma_[n], namely
   sigma_n=(-1)^(n(n+1)/2+1). The transported column action is
   -sigma_n Gamma_[n] for even n and i sigma_n Gamma_[n] for odd n.

The implementation factors out i^n and checks the remaining integral
matrices. In particular the rank-three and rank-five free-output actions
have different signs: -i Gamma_[3] and +i Gamma_[5]. A source bilinear is
not interchangeable with a free spinor-output action.

All 2048 antisymmetric index masks, ranks 0 through 11, are included.
There are 2097152 bilinear entries and 2097152 free-output entries, with
zero residuals. Omitting the right charge is detected on 65536 entries;
omitting the free-output transpose is detected on 31744 entries.
All four validation modes pass. Payload SHA256:
f7befb763943a06ae1ee155ba215e045bdf7ef95af3188cddb18b849afee3bda.
Normal execution took 0.475989s and replay 0.224003s.

These identities specify exact matrix operations. They do not authorize
replacing every indexed two-form in the paper by the same shorthand:
right-index lowering as a tensor operation has its own transpose sign.
Nor do they independently determine which implicit index type a shorthand
expression uses. Keep the printed-index interpretation, physical component
phases, Fourier sign and Grassmann parameter ordering explicit in the next
comparison. No prior sealed first-jet contract is silently modified.
