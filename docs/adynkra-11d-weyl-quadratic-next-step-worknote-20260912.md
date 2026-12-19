# Weyl quadratic closure: current implementation plan

Exploratory worknote, September 12, 2026. No sealed Weyl A2 result yet.

## Constant lifting formulas

The12 GPU witnesses in `weyl_constant_lifting_probe.cu` pass exactly.
They suggest the following inverse Gram operators for the differential
from source biform degree(r,2) to degree(r-1,2):

    r=3: (4+GL)/8 on Q3 H3,
    r=4: (156+G^2 L^2)/520 on H4,
    r>=5: (r-1)/((r-2)(r+1)) on Hr.

Here E_p=sum_a eta_a wedge_x(a) partial_(p_a) is the constant-degree
Koszul adjoint, not the biform column-transfer operator also named E.
The right inverse on the differential image is Inv_r P_source E_p.

Witness eigenvalues of B=P_source E_p P_target delta_x:
r3 primitive2, single trace2/3;
r4 primitive10/3, single trace10/3, double trace26/15;
r5..11:9/2,28/5,20/3,54/7,35/4,88/9,54/5.
These are exact rational witness calculations, not a full inverse proof.

`cuda/weyl_constant_lifting_inverse.cu` now checks Inv_r B=I on every
projected ambient source basis column for r3..11. Primitive normalization
of each projected source column does not change its span. The GPU sparse
residual must vanish exactly. This complete-column run is not sealed yet.
Initial remote launcher574655, results`weyl_constant_lifting_inverse_v1`.
One bad-counter increment needs an atomic correction before sealing.
Initial CAP2048 and batch512 are conservative. After measuring maximum
support, reduce CAP and increase batch size, checking identical results.

## Important simplification of W-to-W A2

Unlike the F-to-F case, a bosonic output component has just one possible
Clifford bilinear factor for each source component and momentum monomial.
For output biform A|B and source U|V, let M_out=A xor B, M_in=U xor V.
The coefficient of p_a in q_FW q_WF multiplies

    xi^T C S_(M_out xor M_in xor {a}) xi.

An H coefficient going one source-form degree upward multiplies
xi^T C S_(M_out xor M_in) xi. Young and trace projectors preserve the
XOR mask, so the constant lifting operators preserve this factorization.
The complete symmetric/antisymmetric bilinear table from suite75 can
annihilate antisymmetric factors exactly. No528-fold component expansion
is required for this bosonic block.

## Bottom W0 calculation

Use the exact P540=540 PiW H2 and WFCHAIN1 bottom coefficients C/1620.
For a fixed output row O and incoming rotated fermion pair I, the pair D
in the FW contraction is forced by D=M_out xor I. If D has size2, define

    L[O,I]=P540[O,(I|D)] * word_sign(D,I),

and otherwise L=0. This is a3025 by55 matrix. Then

    q_FW q_WF coefficient =
      -2/(540*1620) (L C)[O,source,a]
        * word_sign(M_out,M_in xor {a}).

Thus the complete bottom residual can be represented by3025 by(3025*11)
scalar coefficients, not an extra528 spinor-pair expansion. With common
denominator437400 its numerator is

    810 eta_a P540[O,source]
    + (L C)[O,source,a] word_sign(M_out,M_in xor {a}),

with the translation term supported where the projector is nonzero,
which implies M_out=M_in. Discard antisymmetric bilinear factors using
the certified table. Retain all remaining coefficients exactly.

Contract E_p into a9075 by3025 raw lift, apply Q3 H3 and (4+GL)/8,
and verify d1 H0 against every bottom residual coefficient. The bottom
translation is w PiW, not w times the ambient identity.

The projected inverse can be applied with sparse row data or exact limb
matrix products. Do not treat the witness formulas as a certificate until
the complete-column inverse check passes. The first actual W0 residual
must still be checked against the original differential after lifting.

## All-level follow-up

Repeat in source-column batches so middle-level dense biform dimensions
do not force unnecessarily large GPU allocations. Every matrix entry
still has a single Clifford bilinear factor. Normalize and serialize
exact coefficients, with sparse output if materially smaller. Check
source projectors at the first two stages and the final terminal residual.
The cross W-to-G A2 block is momentum-linear and remains a separate task.
No full off-shell or irreducibility conclusion follows from these steps.
