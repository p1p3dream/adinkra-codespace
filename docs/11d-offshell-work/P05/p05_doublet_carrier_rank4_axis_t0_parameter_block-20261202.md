# A parameter-dependent finite block over the observed axis fibre

With \(b=x_2\) free, the axis equations \(R,g_4\) have a finite generic algebra over \(\mathbb F_{13}(b)\). The unsaturated rank lies between **14,732 and 23,456**. The retained simple factors above \(b=9\) give an exact finite étale formal block of **rank 1,550**. On this block the norm of the scaled \(g_5\) is
\[
 8(b-9)\pmod{(b-9)^2}.
\]
Thus this block's norm has a simple zero at \(b=9\). This is a parameter-dependent formal factor with a certified rank, **not** the norm on the entire retained generic algebra or an enumerated global length.

## Generic rank bound before removing chart boundaries

Set \(x_1=12+t,\ x_3=z\). The \(z\)-leading coefficient of \(R(t,b,z)\) is a nonzero constant modulo 13, so normalize it to monic degree eight. The quotient by \(R\) is free on \(1,z,\ldots,z^7\) over \(\mathbb F_{13}[b,t]\). In this basis write \(M_4\) for multiplication by the reduced scaled \(g_4\) and \(N_4=\det M_4\). The saved \(b=9\) specialization has \(N_4\) of degree 14,732 in \(t\), so \(N_4\) is not identically zero with \(b\) free. Reduction does not raise total degree and the circuit degree bound for \(g_4\) is 2,932. The matrix entry in row \(i\), column \(j\), indexed from zero, has \(t\)-degree at most \(2932+j-i\). The determinant therefore has degree at most \(8\cdot2932=23456\). Over \(\mathbb F_{13}(b)[t]\), Smith form identifies the untrimmed quotient's length with \(\deg_tN_4\), proving the bound.

The symbolic leading coefficient \(L_4(b)=\operatorname{lc}_t N_4\) is an exceptional parameter factor until its actual degree and polynomial are known. After inverting it the untrimmed algebra is finite free over the parameter base: the norm makes \(t\) integral there, and each specialized multiplication presentation stays injective over the polynomial ring in \(t\) and has the same cokernel length. No special fibre of \(L_4\) is excluded by this argument.

## Selecting only the proven regular factors of the saved fibre

The checker reuses the exact \(b=9\) coefficient arrays, rather than sampling another constant line. It factors the one norm \(N_4\) to locate possible \(t\)-residues, and then takes the **joint \(z\)-gcd of \(R,g_4\)** over each residue field. It tests the indicated units on each resulting closed point, not merely the vanishing of a norm. At this intermediate stage \(g_5\) is deliberately not imposed.

| First failing condition at \(b=9\) | Geometric support degree |
|---|---:|
| Leading quartic coefficient zero | 62 |
| Lambda norm zero | 94 |
| Scaled rank pivot zero | 8 |
| Recovered-sheet unit zero | 85 |
| Retained rank/scale open | **1,550** |

The retained support consists of eight closed points. Their exact degrees, factors and local tests are listed in the receipt. At every retained point the two-square derivative of \((R,g_4)\) in \((t,z)\) is a unit. Its local length in this fibre is therefore one, even when the same \(t\)-factor has additional excluded points. This verifies a total retained length of 1,550, not just a support count. The **full** three-square H Jacobian is a final test where \(g_5=0\); no scaled-versus-unscaled assertion about that test is used at points where \(g_5\ne0\).

Over \(\mathbb F_{13}[[s]]\), \(s=b-9\), the unit two-square derivatives give unique Hensel continuations of all eight retained closed factors over their unramified residue extensions. This is an exact finite étale product of rank 1,550 on the specified formal block. It contributes at least that much to the retained generic rank after extending scalars to \(\mathbb F_{13}((s))\). It does not capture branches that leave every affine chart or specialize into the excluded boundary.

## Norm of \(g_5\) on the retained finite free block

For every retained factor the actual \(z\)-root is evaluated in its residue algebra. The norm is taken of this value of \(g_5\), not inferred by intersecting two separate \(t\)-norm zero sets. Seven residue factors have \(g_5\) a unit and the product of their residue norms is \(6\bmod13\). Only the marked rational factor has \(g_5=0\); the archived full Jacobian is a unit there. Using the already certified scaled left differential, varying \(b\) gives \(dx_1/db=8,\ dx_3/db=0\) on its \(R,g_4\) branch. Thus \(dg_5/db=10\bmod13\) there. That single factor supplies the first-order zero and the norm of the full formal block is \(6\cdot10\,s=8s\bmod s^2\). No new marked pin was solved.

As a separate parameter-arithmetic check, propagate \(s\) through the exact fraction-free circuit modulo \(s^2\), retaining both polynomial coefficient layers in all eight \(z\) slots. This is **not** a second constant line. All 26,016 gates completed in about four seconds. The special coefficients agree with the frozen slice. The raw determinant leading observations are

| Norm | Special \(t\)-degree | First \(b\)-derivative \(t\)-degree | Coefficient of that \(t\)-power modulo \(s^2\) |
|---|---:|---:|---|
| Raw \(N_4\) | 14,732 | 14,732 | \(1+4s\) |
| Raw \(N_5\) | 16,465 | 16,465 | \(6+s\) |

There is no observed first-order leading drop, but a higher \(t\)-power with coefficient divisible by \(s^2\) is not ruled out. These rows are raw norms, with boundary factors still present; they are not the retained norm quoted above.

## What must still be inverted and recorded in a global computation

The chart functions already tested are the quartic leading coefficient, lambda norm, selected rank frame, and the recovered response, graph and nonzero-scale units. The three-square left Jacobian remains a final unit check on actual H solutions. Over \(K=\mathbb F_{13}(b)\), a global finite matrix computation can clear all recovered rational denominators into the chart-unit product \(U\) and retain the stable image of \(M_U^L\), with \(L\) any upper bound for the raw algebra length. This removes exactly the generalized zero part of \(U\), not any factor guessed from a modular norm. The global retained norm is then the determinant of \(M_{g_5}\) on that image.

In parameter space that calculation must preserve **all** exceptional factors: \(L_4(b)\), denominators of the chosen finite algebra and frame, the numerator of a nonzero stable-image rank pivot, and the determinant of \(M_U\) on the retained image. Any further fraction used for a separator also introduces its own exceptional factors. Those explicit global polynomials are not yet available; no fibre has been implicitly dropped by naming them. A generic nonzero norm would not decide any of these exceptional fibres. The formal calculation used no parameter inversions inside its retained block.

[Retained-block checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_t0_parameter_block.py) · [Dual-parameter checker](../../../scripts/offshell11/p05_doublet_carrier_rank4_axis_t0_parameter_jet.py) · [Block receipt](p05_doublet_carrier_rank4_axis_t0_parameter_block-20261202.json) · [Parameter jet receipt](p05_doublet_carrier_rank4_axis_t0_parameter_block-20261202.jet.json).
