# The \(m=4\) raw \(N=8\) extraction span contains no nonzero closed class

1 December 2026. This tests only the two \(m=4\) symbols in the [raw scalar, weight-13 diagnostic](scalar-superfield-pure-spinor-raw-n8-diagnostic-20261201.md). It applies at split nonzero complex null momentum. It is not a veto for the sum over all five momentum degrees.

## All four product columns

At \(m=4\) the boost-allowed symbol has \(b=0\) and exactly five radical derivatives, with no active derivative. The pure-spinor coefficient space \(P_{3,0}\) is the cubic symmetric spinor modulo the invariant quadratic times the spinor. In the dual, use the harmonic cubic realization in \(\operatorname{Sym}^3 S_{16}\); this removes that ideal without evaluating at generic unconstrained \(\lambda\). It is the direct sum of highest weights \((3,3,3,3)\) and \((3,1,1,1)\) in doubled orthogonal coordinates, of dimensions \(672\) and \(128\). Each occurs once in \(\Lambda^5R\), giving the two \(X_4\) symbols. No null-rotation rows remain at this top boost weight.

Use the archived transverse Chevalley normalization for the two spinor halves. Identify the dual of \(P_{3,0}\) with the harmonic polynomials by the invariant spinor pairing. Each symbol is normalized by sending a primitive highest vector of the harmonic summand to a primitive highest vector in \(\Lambda^5R\). The two \(N=8\) input singlets are normalized as the embeddings of the active dual \(44\) and \(84\) into \(\Lambda^8R\), taking the chosen highest vector to its primitive exterior highest vector. This is the active Morita convention with the even carrier in both cases. A change of unit in any of these four lines does not affect the span, but all numbers below use the specified primitive choices.

The exact raising matrices for these four pairs are small. In the two source exterior highest spaces, the input widths are \(52,70\), with ranks \(51,69\). The harmonic/exterior highest panels for the symbol channels have widths \(1,1\) and \(5,27\), respectively. Their kernels are one-dimensional. Applying common lowering words gives \(672+128=800\) independent harmonic dual coefficient vectors, with simultaneous relations checked at \(65521\) and \(65537\). All exported products themselves are exact integers, not modular reconstructions.

For the four products, apply the indicated symbol to the harmonic dual test vector and wedge the resulting exterior-five vector on the left of the exterior-eight source. The [coordinate receipt](scalar-superfield-pure-spinor-raw-n8-m4-columns-20261201.json) exports each full column in a reduced form: evaluate on the fixed highest active dual vector of its designated 44 or 84 summand, with all harmonic dual coordinates indexed by their lowering words. This is injective on equivariant product tensors. If the highest-active restriction of such a tensor is zero for every harmonic input, equivariance moves any lowering of the active argument back to actions on the output and on the already complete harmonic input space, so the whole tensor is zero. The coordinate counts are:

| Symbol channel | Source singlet | Nonzero highest-active coordinates |
|---|---:|---:|
| 672 | 44 | 0 |
| 672 | 84 | 1,207 |
| 128 | 44 | 220 |
| 128 | 84 | 318 |

## Three exact closure rows suffice

All \(m=4\) products are in \(b=0\). Therefore their \(b=1\) closure condition is solely the radical part \(d_R\) of \(d_3\), given by one extra radical wedge. Closure can be **disproved** by testing this bidegree at certified pure-spinor points; no claim of closure is inferred from zero evaluations. In the same zero-based Chevalley coordinates, take the three points and output rows listed in the receipt. Their active and radical self-pairing quadrics vanish because they contain no complementary spinor pair. In the mixed transverse vector quadrics the sums of the doubled transverse weights have \(\ell^1\) norms \(4\) or \(6\), never a weight of the vector \(9\), so these quadrics also vanish. This verifies the points without an unbound relative phase between spinor halves. Test the \(b=1\) piece separately from the \(b=0\) active differential; the pure-spinor ideal preserves the boost separation.

With column order \(672\times44,\ 672\times84,\ 128\times44,\ 128\times84\), the three \(d_R\) rows are
\[
 \begin{pmatrix}
 0&2&0&0\\
 0&0&156&0\\
 0&6/5&0&624/5
 \end{pmatrix}.
\]
They come from exact rational evaluation on the harmonic cubes of, respectively, \(e_{15}\), \(e_8+e_{15}\), and \(e_2+e_{15}\) in the active labels, with radical labels \(e_6,e_9,e_6\). The output wedge rows and active 44/84 evaluations are in the receipt. The determinant on the three nonzero product columns is \(194688/5\). Therefore a closed linear combination of the four products has zero output: the three nonzero columns are eliminated already by \(d_R\), and the other column is identically zero.

The reference \(84\) is [closed and non-exact](scalar-superfield-pure-spinor-physical84-backward-gate-20261201.md). If a product span vector could equal it modulo actual \(\operatorname{im}d_2\), that product vector would be closed by \(d_3d_2=0\), contrary to the preceding result unless it were zero. Zero cannot represent the non-exact class. Thus this restricted span fails in the actual quotient. No top trace, assumed cohomology row, or symmetric rank guess is used. This is not a requirement that an extraction be closed on arbitrary source fields; the elimination was applied only to the prospective product combinations in this restricted slot.

Other momentum degrees can contribute to the same output and closure bands, so these rows cannot exclude cancellations with their columns. A full covariant span test or single-operator pencil test remains open. No new gauge, weight, kinetic, or GPU job was used. The [small exact replay](../scripts/offshell11/build_quartic_pure_spinor_raw_n8_m4.py) reproduces the receipt byte for byte.
