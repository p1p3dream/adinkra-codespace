# One derivative repairs the theta-28 four-form extension

September 12, 2026.

## Result

Although the undifferentiated theta-28 four-form block has no ambient
polynomial extension, its FIRST covariant derivative does. In the fixed
normalization, the explicit ambient operator is

```
2 p_e F_(C,G) = -4 O0_e + 3 O2_e + O4_e  on C.
```

The right-hand side is polynomial of momentum degree two on the entire
ambient theta-28 spinor-four space. This proves that the minimal derivative
dressing for this block is exactly one. It does not prove that one
derivative suffices at all theta levels or for the Weyl-curvature block.

## 1. Tensor conventions and formula

Put H3_abc=C Gamma_abc and H4_abcd=C Gamma_abcd, with lower gamma indices.
For antisymmetric spinor bilinears B,D define the six-term spinor wedge

```
[B,D](v0,v1,v2,v3)
 = B01 D23 - B02 D13 + B03 D12
 + B12 D03 - B13 D02 + B23 D01.
```

This notation always refers to the spinor-four input, not a spacetime
wedge. Ordinary spacetime exterior products use ordered components.
Define

```
A_abc=[C,H3_abc],
I_ab=p^q H3_qab,
J_abc=p^q H4_qabc,
R_ab|cd=sum_(t,q) eta^tt p^q [H3_tab,H4_tqcd],
S_e,bcd=R_eb|cd-R_ec|bd+R_ed|bc.
```

Then

```
O0_e,abcd = p_e (p wedge A)_abcd,

O2_e,abcd = [I_ea,J_bcd]-[I_eb,J_acd]
           +[I_ec,J_abd]-[I_ed,J_abc],

O4_e,abcd = (p wedge S_e)_abcd.
```

The order tq in H4_tqcd is intentional. Replacing it by qt changes the
sign of R. All contractions use the pinned Lorentz metric. At the tested
point p_a=(1,1,0,...), p^a=(-1,1,0,...).

Every displayed tensor is Lorentz-covariant and is defined on arbitrary
spinor-four input. No momentum denominator or fixed chart vector appears.

## 2. Complete candidate-space control

For this block the coefficient space over the null-cone ring is

```
Hom(Sym^2 V tensor Lambda^4 S, V tensor Lambda^4 V)
 / (p squared times Hom(Lambda^4 S, V tensor Lambda^4 V)).
```

The exact Weyl-character calculation gives dimension 6 before the relation,
and one p-squared relation, leaving dimension 5. The source contributions
are 165 twice, 5005 once, 4290 once, and 17160 once. Two separately formed
tensor-product character calculations give these matching counts; simple
Weyl reflection invariance is checked on the complete weight histograms.

The six displayed-in-code contraction candidates span rank 5 on the full
ambient fibre at all three primes. This supplies the matching
characteristic-zero lower bound, so their span is complete in this
homogeneous category. Their restriction to C has rank 3, and adjoining
the required p tensor T12 target still gives rank 3 at those primes.
This preliminary modular fit is not the final existence proof.

## 3. Exact global join

The final device acceptance condition uses the frozen identity

```
-24 O0 + 18 O2 + 6 O4 = p tensor T12,
T12=12 F_(C,G) on the constrained source.
```

All coefficients are integers. The fixed identity has ZERO residuals on
all 25,180 eligible spinor quadruples and all 11*330 derivative-four-form
output coordinates: coverage of 91,403,400 entries, with exact support
compression. The gamma/charge XOR support relations are verified for all
basis tensors. The target support is separately checked by dense evaluation
of all 8,309,400 undressed source/output entries. Thus structural zeros
outside the stored buckets are accounted for, not sampled away.

Changing the three used coefficients separately gives respectively
75,264, 164,864, and 222,208 residuals. Both ordinary replays and both
sanitizer replays reproduce the report and binary payload exactly.
Maximum absolute candidate/target coefficient in the probe is 48;
Gram accumulation and fixed-identity arithmetic use int64.

Lorentz covariance transports the full fibre identity over the nonzero
complex null orbit. Polynomial torsion-freeness then gives the identity
on polynomial constrained sections, including their unique extension
through the origin. The same argument was used for the theta-29 block.
The complete character space and the earlier degree-zero obstruction
establish minimal derivative degree one for THIS four-form block.

## 4. Boundary and next bounded test

Taking p tensor G changes the target; it does not contradict the no-go
for G itself. On X this derivative target identifies the same physical
four-form data, but recovering G uses a nonvanishing momentum chart.
No polynomial inverse or off-shell closure is asserted.

Theta 30 and theta 29 already have undressed extensions, so their first
derivatives are immediate. The next unresolved block at dressing degree
one is the theta-28 Weyl curvature. Inventory its finite coefficient space
before building operators. A successful four-form block alone is not a
full scalar comparison or a decomposition of the raw superfield.

The all-level factored construction with dressing degree sixteen remains
the proven upper bound described in
`adynkra-11d-covariant-derivative-dressing-contract-20260912.md`.

## Receipts

- `results/scalar_theta28_dressed_inventory_v1`
- `results/scalar_theta28_dressed_fourform_v1`

Both pass full custom-kernel memcheck and racecheck, exact repeated
execution, and source/artifact/binary provenance checks. These are
GPU coefficient calculations with host orchestration and file handling.
