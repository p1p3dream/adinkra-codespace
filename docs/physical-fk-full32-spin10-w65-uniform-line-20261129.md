# A minimal Spin(10)-equivariant uniform line realization

29 November 2026. The timelike little-group Gram gate is solved for \(M=1_-\oplus10_-\oplus54_+\). This is a real, full-32, uniform-kinetic polynomial construction over \(\mathbb R[t]\) on \(p=t e_0\). It is not a Lorentz-equivariant construction over eleven momentum components.

## 1. Two exact reduced rows

Let \(S_+\) be the complex half-spinor giving the Fock polarization of the minimal real Clifford module. Write \(H_{54}\), \(A_{120}\), \(S_{\rm tr}\), and \(R_{288}\) for the old traceless metric, spatial three-form, gamma trace and gamma-traceless vector-spinor. The relevant complex \(D_5\) Hom multiplicities are all one:
\[
\begin{array}{c|cc}
 \text{input}&\text{trace channel}&\text{gamma-traceless channel}\\ \hline
 S_+\otimes H_{54}&0&144_-\\
 S_-\otimes H_{54}&0&144_+\\
 S_+\otimes A_{120}&16_-&144_+\\
 S_-\otimes A_{120}&16_+&144_-
\end{array}
\]
There are no additional old trace or old gamma-traceless channels. In the \(54_+\) multiplicity branch the \(H_{54}\) copies occur at Fock degrees \(0,4,8,12,16\); \(A_{120}\) at \(2,6,10,14\); \(144_-\) at \(1,5,9,13\); and \(144_+\) at \(3,7,11,15\).

Use metric embeddings in the real degree \(0/16\) pair and the positive three-form component in the real degree \(2/14\) pair. For the \(144_-\) cross pairing, the metric contributes only at degree 1. The three-form contributes at degree 1 and potentially degree 13. The latter is conjugate to the degree 2 to degree 3 creation channel. Thus the two rows have support \((c,0,0,0)\) and \((d,0,0,e)\) in degree order \(1,5,9,13\).

The [exact reduced checker](../scripts/fk/seal_component_full32_spin10_w65_gram.py) constructs the highest vectors, not just vectors of the right weight. It uses the five simple root equations on a five-mode exterior spinor model and imposes the trace map on the symmetric-vector factor. The weight spaces for source degree-2 \(120\), target degree-1 \(144_-\), and target degree-3 \(144_+\) have dimensions \(32,5,111\), with raising-and-trace ranks \(31,4,110\). In their printed rational bases the highest-vector norm squares are \(63/5,3,70/3\). In the symmetric monomial convention a mixed \(v_i v_j\) has norm squared \(1/2\) and a diagonal product has norm one. With that invariant pairing, the projected metric creation, three-form contraction and three-form creation coefficients are \(1,3,10\) respectively. In particular the two rows are independent.

The real structure is explicit. In orthonormal Fock creation modes labeled \(0,\ldots,15\), it is the antilinear map
\[
  z_I\longmapsto (-1)^{\sum_{i\in I}i}z_{I^c}.
\]
It squares to one and exchanges creation and contraction; it commutes with the real Clifford generators \(\epsilon_j+\iota_j\) and \(i(\epsilon_j-\iota_j)\). Thus conjugate degree components are chosen together, not fit independently by chirality. A normalized real pair of source degrees contributes \(1/\sqrt2\) in each chiral component, which cancels the \(\sqrt2\) in a unit complex polarized Clifford generator. A unit-old-norm three-form has positive-branch norm squared \(7/5\) by the [old trace calculation](physical-fk-full32-spin10-branching-gram-20261129.md). These give the exact normalized squared row magnitudes
\[
 |c|^2=\tfrac13,\qquad |d|^2=\tfrac13,\qquad |e|^2=\tfrac{10}{21}.
\]

## 2. The old target and its real shared embedding

The old chart is fixed by the authenticated Clifford archive. All raw \(B\) and \({\rm FB6}\) entries on \(e_0\) are exactly reconstructed from the covariant gamma tensor words. The gamma commutators with every compact spatial rotation generator and invariance of their spinor pairing are also checked. The normalized kinetic forms on the spatial metric and three-form are \((\operatorname{tr}(hh')-\operatorname{tr}h\,\operatorname{tr}h')/4\) and the exterior metric times \(1/2\); on the spatial vector-spinor \(E_*=I-YY^{\mathsf T}\), with \(Y_j=\Gamma_j\). These literal formulas establish compact covariance of the old inputs, not just Cartan weight agreement.

On unit highest old metric and three-form inputs and unit polarized charge, the physical \(F={\rm FB6}/6\) gamma-traceless target has squared norm **2** in each of the selected channels. This is measured using exact Gaussian-integer weight projectors built from the five spatial gamma plane products, with rational norm bookkeeping before normalization. The metric test uses charge doubled weight \((-1,1,1,1,-1)\); the three-form creation and contraction tests use \((1,-1,-1,1,1)\) and \((1,-1,-1,1,-1)\). Each numerator is spatially gamma-traceless. Thus the archived phase and amplitude of each one-dimensional channel can be used as the target, not replaced by an arbitrary numerical fit.

The embeddings are chosen as follows, using the **same** maps for forms and cross arrows:

1. **Trace scalar and trace spinor.** Put the old scalar into a real invariant vacuum pair in \(1_-\) with its prescribed negative norm. Embed the old gamma trace by sending \(F_x\) of the old scalar to \(\Gamma_x\) of that embedded scalar. This defines an isometric isomorphism onto the scalar-branch Fock trace, by the old isometry and the norm identity for each charge. It fixes the actual trace phase.
2. **Three-form trace channel.** On the degree \(2/14\) pair of \(1_-\), let \(\mathcal A z\) be \(x\mapsto P_{\rm tr}^{\rm amb}\Gamma_x z\), using positive magnitudes of the negative forms to take its adjoint. The oscillator count gives \(\mathcal A^*\mathcal A=4I\); the two conjugate single-copy trace channels exhaust the relevant equivariant Hom. Therefore the negative three-form embedding is \(\mathcal A^*(i_{\rm tr}F_{\rm tr})/4\), using the actual old trace map, not just its norm. Its signed Gram is the verified \(-I/5\).
3. **Positive metric and three-form.** Embed the old metric in the \(54_+\) degree \(0/16\) pair with its exact old positive form. Embed the positive three-form part in the degree \(2/14\) pair with signed Gram \(7I/10\) in old three-form coordinates. Its common real-pair phase is still free, independent of the already fixed \(1_-\) component.
4. **Gamma-traceless spinor.** Embed its positive part solely in the degree \(1/15\) pair of \(54_+\) with squared norm factor 6. Fix the degree-1 phase using the actual metric channel, for which \(\left|\sqrt6\,c\right|^2=2\); the degree-15 phase is its real conjugate. Fix the independent degree-2 phase of the positive three-form embedding to match its actual contraction channel, since \(\left|\sqrt6\,d\right|^2=2\) also, and take its real conjugate at degree 14. The other \(144\) degrees need not be used. Embed the negative part of that same old gamma-traceless space into any unit real conjugate pair in \(10_-\), with squared norm factor 5. This changes its signed pullback to \(6-5=1\) and cannot affect old cross arrows, since the old even images have no vector-multiplicity component.

All phase choices above mean unitary equivariant maps between the indicated irreducibles, fixed by their action on a normalized highest vector and extended by the group. The displayed real structure fixes the opposite chirality. This is an exact prescription for the old cross maps, not merely equality of their summed norms. In the scalar, metric, three-form, trace and traceless decomposition, different types are orthogonal by the invariant forms. The pullbacks are therefore exactly the original \(K_*,E_*\), including \(-1/5+7/10=1/2\) on three-forms. The prescribed forward \(F_a\) then gives the reverse \(B_a\) by the authenticated adjoint and the same signed orthogonal projections. There are no remaining old trace or gamma-traceless Hom channels to fit in this construction.

## 3. Extend the actual line, not the eleven-dimensional momentum space

Take the minimal real Clifford module tensored with real \(1_-\oplus10_-\oplus54_+\), with the declared invariant sign on each multiplicity sector. The orthogonal old embeddings have nondegenerate pullback, so their kernels of signed projection supply genuine complements. Its line quotient has \(2{,}129{,}920\) directions in each parity. With constant Clifford-to-boson blocks \(B(t)=\widehat B\), \(F(t)=t\widehat F\), and forms \(K_B(t)=t^2G_B,\ K_F(t)=tG_F\), the exact 32-charge Clifford and action relations follow as in the [uniform polynomial line](physical-fk-full32-polynomial-timelike-line-20261129.md). The raw old tails, with their unchanged \(t\)-times-gauge and actual old arrows, are added by the same lower-triangular construction and constant gauge right inverse. The geometric tail split on this line is \(\operatorname{Spin}(10)\)-invariant. No inverse momentum is needed. At nonzero \(t\) the auxiliary kinetic forms are nondegenerate on their complements. The lower bound from the [branching and Gram obstruction](physical-fk-full32-spin10-branching-gram-20261129.md) makes 65 minimal only for this specified invariant uniform-kinetic orthogonal-compression class.

[Receipt](../results/component_euler_action_signature_20261129/full32-spin10-w65-gram-exact.json). The numerical certificate checks small projected highest-weight pairings, invariant norms, actual old tensor formulas and the real Fock signs. The representation and old-arrow claim uses the exact equivariant assembly above, not an entrywise matrix of the full carrier.

The \(\operatorname{Spin}(10)\) stabilizer is not the Lorentz group. A lift under boosts, a regular eleven-momentum gauge/action presentation and the absence of extra modes on the nonzero null cone remain unresolved. There is no irreducibility or independent frozen F/K claim.

The [eleven-momentum gates](physical-fk-full32-lorentz-boost-gates-20261129.md) give two later obstructions to extending this fixed raw inventory: its even field character is not an honest Lorentz restriction, and a raw-covariant continuation of the exact constant-return line has insufficient even gauge motion.

## Replay the original witness

From the repository root, with NumPy and SymPy available, run the factorized checker against the two archived input receipts. It verifies the SHA-256 values of the gamma, charge-arrow and Euler binaries before using them. Use a new output path so the saved receipt is not overwritten.

```sh
r=results/component_euler_action_signature_20261129
out=$(mktemp -d)
python3 scripts/fk/seal_component_full32_spin10_w65_gram.py "$PWD" \
  "$r/real-projective-witt-obstruction-exact.json" \
  "$r/full32-spin10-branching-exact.json" \
  "$out/full32-spin10-w65-gram-exact.json"
cmp "$out/full32-spin10-w65-gram-exact.json" "$r/full32-spin10-w65-gram-exact.json"
```

Expected receipt SHA-256: `3b591c82491c9a2604564c1d26998cb6016c77aae411060e5718513a886727a6`.
