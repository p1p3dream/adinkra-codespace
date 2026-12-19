# A trace-compensated source with an exact two-band descendant

19 November 2026. This is an auxiliary-extended local source, not a replacement of the frozen 77-column family. It uses the [dual-typed metric section](physical-fk-dual-local-gauge-and-susy-boundary-20261119.md) and the [1728 coupled source](physical-fk-coupled-threeform-rarita-20261119.md). It avoids the independent physical-image correction forced by the earlier 1024-component gravitino parent.

## One extra spinor acts only as a compensator

Write the odd spinor two-form as \(\mathcal U=U+W^2\chi\), where \(U\) is in the 1408 and 320 Clifford bands and \(\chi\) is an independent odd spinor. The source dimension is 1,760, including the original 1,728 and the additional 32. Keep the one-derivative \(A_U\) on \(U\) alone. In particular its coefficient on the trace band is zero. Define
\[
 \mathcal T=C^{-1}D(A_{H,\Psi}+A_U)-p\wedge Z,\qquad
 Z=\tfrac{28}{25}P_0 U+\tfrac8{11}P_1U+W^2\chi.
\]
The Clifford split of this full spinor three-form is
\[
 \mathcal T=-\tfrac14 W^2\psi+U_3+W U_2,
 \qquad T U_3=T U_2=0.
\]
All operations are polynomial in the ordered derivatives and momenta. Taking an outer curl cancels \(p\wedge p\wedge Z\). Consequently
\[
 C^{-1}D G_4=-\tfrac14 W^2(p\wedge\psi)+p\wedge(U_3+W U_2).
\]
Both terms are closed, and there is no independent physical-image correction of the kind forced by the earlier \(Y\) sector. The [prolongation obstruction](physical-fk-unchanged-descendant-nonnull-obstruction-20261119.md) is avoided by the two displayed primitive terms, not by weakening a gauge identity.

## Exact local gauge composition

For an even two-form gauge parameter \(B\), use
\[
 \delta_B U=(\tfrac{25}{28}P_0+\tfrac{11}{8}P_1)C^{-1}DB,
 \qquad
 \delta_B\chi=\tfrac1{220}T^2 P_2 C^{-1}DB.
\]
These give \(\delta_B A=p\wedge B\) and \(\delta_B Z=C^{-1}DB\), so \(\delta_B\mathcal T=0\) as a formal operator, not just after applying its curl. The separate spinor parameter \(\epsilon\) shifts \(\chi\) by \(\epsilon/4\). It leaves \(A\) unchanged, and the split gives exactly \(\delta_\epsilon\psi=p\epsilon\) and zero auxiliary variation. The original vector gauge continues to act only on the typed metric source; its existing strict potential and both hooks are unchanged.

The exact coefficient receipt covers all 55 \(B\) columns, 1,760 derivative coefficients reconstructing \(Z\), and 352 spinor-momentum coefficient checks against the independent Rarita gauge. Thus the auxiliary-extended source has the ordinary target gauge variation \(L K=G\), with \(L\) the full potential and auxiliary extraction and \(G\) zero on the auxiliary rows. Taking standard curvatures gives \(F K=0\); the ordinary target Euler arrows annihilate the corresponding gauge variations. The former \(Y\) obstruction did not apply to this changed extraction: the compensator is absent from \(A\), enters \(\psi\) only by a gradient, and is not asked to carry dynamical gravitino data.

## Reducibility and the full-superfield quotient

There is a finite, local parameter resolution with the ordinary target tower as a chain projection. Add a one-form parameter \(v\) and let the source arrow use \(B-p\wedge v\). Explicitly,
\[
 \widehat d_1(\lambda,t)=(p\wedge\lambda,\lambda+p t),
 \qquad \widehat d_2(s)=(-p s,s).
\]
These maps compose to zero. Projection onto \(B\) at the first level, onto \(\lambda\) at the next, and \(s\mapsto -s\) at the last reproduces the ordinary target tower. The projection of the physical gauge parameter still gives \(p\wedge B\).

At fixed nonzero momentum, and also for columns of the free polynomial operator module, this parameter resolution is exact at its linked source-gauge parameter spaces. To see the nontrivial part, suppose the \(U\) variation from \(B'=B-p\wedge v\) vanishes. The already checked target arrow gives \(p\wedge B'=0\), while \(C^{-1}DB'\) can only occupy the trace band \(W^2\chi_{B'}\). It follows that \(W^2(p\wedge\chi_{B'})=0\). The full spinor-one-form \(W^2\) is injective: \(T^2W^2=144I+36WT\) has nonzero eigenvalues 144 and 540. Thus \(\chi_{B'}=0\) and \(DB'=0\). A nonzero entry of the spinor anticommutator then gives \(B'=0\) at nonzero momentum. As a polynomial identity, it gives the same conclusion since the momenta are central and do not have torsion in the free PBW module. The independent \(\epsilon\) must now vanish. The metric parameter is also zero if its target gradient vanishes. The remaining kernel is exactly \((p\wedge v,v)\), which is the image of \(\widehat d_1\). The latter has kernel \((-p t,t)\), and \(\widehat d_2\) is injective. This argument does not claim the absence of zero-mode reducibility at \(p=0\) for arbitrary fields.

Let \(S\) denote the enlarged source-superfield module and \(L\) its full extraction including the two primitive potentials. Then
\[
 S/(\ker L+\operatorname{im}K)\simeq \operatorname{im}L/\operatorname{im}G.
\]
The quotient uses full superfields, not a single evaluation at \(\theta=0\). Because \(D\) and \(p\) supercommute with the supersymmetry generators, the Lorentz-typed maps intertwine the parity-shifted superspace action. Explicitly, for an operator block of derivative parity \(\pi_i+\pi_j\), assigning \(Q_i=(-1)^{\pi_i}Q\) on the graded coordinate copies gives \(Q_jL_{ji}=L_{ji}Q_i\). The same sign rule applies to \(K\). Therefore the full-superfield quotient inherits the supercharge algebra. This is not a claim that its bottom fields by themselves carry the algebra.

## Physical jets and the remaining gate

The independent \(U\) reaches the full 165 three-form at top \(D\) order and all of the 320 and 32 Rarita types at top \(D^2\) order. The same top \(D^2\) extraction has nonzero witnesses in both primitive auxiliary irreducible types, 3,520 and 1,408. Each output type occurs once and the typed maps are Lorentz-equivariant; their nonzero witnesses therefore prove surjectivity of the corresponding highest-jet symbol. At a point the lower momentum terms can be handled after the independent highest jets. The compensator is not the source of the non-gauge gravitino directions.

The [pointwise equation and Ward check](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/pointwise-equation-and-ward.json) binds the typed metric rank and the five new highest-jet witnesses. The resulting joint symbol reaches all \(66+165+352+3520+1408=5511\) bottom coordinates. The independent null Euler matrices have ranks 11, 36 and 192, and their gauge ranks are 11, 45 and 32. Setting the primitive values to zero and taking the pointwise Euler quotient therefore gives the full \(44+84\mid128\) without losing physical directions.

The remaining gate is a constrained finite physical equation complex or an auxiliary action. In particular, the existing scalar Ward obstruction persists on the enlarged single-evaluation quotient. The independent scalar first jet can be chosen as before, with \(H=0\), and the new source jets can cancel all three-form, Rarita, and primitive auxiliary values at the evaluation point. The metric is still zero initially; its supercharge translate has exact \(R_{0202}=-2\). Thus even including both primitive auxiliary values in that single evaluation does not create a closed finite component multiplet. The exact superfield quotient is genuine, but does not supply such a reduction, an action, or an irreducibility theorem.

The executable map in `src/physical_fk_trace_compensated_map.rs` emits ordered PBW potential, gauge, curvature and primitive correction columns for the new 1,760-dimensional block. Its direct composition test verifies all 55 ordinary three-form and 32 Rarita gauge columns, including the vanishing auxiliary outputs. A separate replay differentiates the actual emitted four-form and reconstructs it from the Rarita and primitive parts, including all formal momentum coefficients and all three Bianchi checks on the selected inputs. The [gauge and highest-jet receipt](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/trace-compensator-gauge-and-jets.json) and [emitted curvature replay](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/emitted-curvature-replay-final.json) record the results. The independent 77-column result keeps its original scope.
