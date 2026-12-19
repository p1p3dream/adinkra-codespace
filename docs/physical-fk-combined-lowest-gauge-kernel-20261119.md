# Low-weight gauge completeness and higher-order invisible directions

19 November 2026. This result concerns the declared auxiliary-extended source \(H_{320}\oplus\Psi\oplus\mathcal U_{1760}\), with its literal Eq. (25) metric and strict trace-compensated matter maps. It is not the frozen 320-source construction or a statement about the 77-column kernel.

## Operator grading and gauge reduction

Work over \(\mathbf Q(i)[p_0,\ldots,p_{10}]\), with ordered exterior \(D\)-words as a free basis of the PBW algebra. Assign \(w(D)=1\) and \(w(p)=2\). Write the respective operator weights in a source column as \((n-2,n-1,n)\), for \(H,\Psi,\mathcal U\); a negative weight means that block is absent. All linear spaces below are spaces of operator columns, not pointwise fields.

For \(n=0,1,2\), \(R(h)=0\) forces \(H=\Psi=0\). At \(n=0\) there is no metric block. At \(n=1\) the only metric source coefficient is an algebraic scale, with \(h=-2\eta\Psi\). At \(n=2\), the \(32\cdot66\) momentum-free metric coefficients have exact rank \(352\) on the \(320\) algebraic frame shifts and \(32\) one-\(D\) scale shifts. Each independent exterior coefficient of the resulting metric is detected by the Riemann symbols on the eleven coordinate axes: \(p=e^a\) detects \(h_{bc}\) in \(R_{abac}\) whenever \(a\) differs from \(b,c\). This independently checks the first metric grade relevant to the frozen typed \(H,\Psi\) subblock as well.

If the four-form and Rarita curvatures vanish, polynomial Koszul exactness, applied to each ordered exterior coefficient, gives \(A=p\wedge B\) and \(\psi=p\epsilon\), with \(w(B)=n-1\) and \(w(\epsilon)=n\). No momentum denominators are needed. The already verified ordinary source gauges set both potentials to zero. The primitive curvature is redundant in this reduced system: the corrected descendant is
\[
 \Theta=\nabla G_4+\tfrac14 W^2 R_\psi,\qquad \nabla=C^{-1}D .
\]
With \(A=\psi=0\), write \(Z=J\mathcal U\) with the invertible constant map \(J=\frac{28}{25}P_0+\frac8{11}P_1+P_2\). The two necessary and sufficient conditions on the remaining matter variation are
\[
 A_U(J^{-1}Z)=0,\qquad C_p Z=T^2(p\wedge Z)=0 .
\]
The second condition is precisely the vanishing of the gravitino projection, since \(T^2 W^2=144I+36WT\) is invertible on spinor one-forms. At any weight, two pure-matter representatives with \(A=\psi=0\) differ by an ordinary gauge exactly when their \(Z\) difference is \(\nabla B\) with \(p\wedge B=0\). The vector gauge cannot account for such a difference; its metric variation is the ordinary symmetric gradient, injective on formal operator columns. The independent spinor shift cannot occur because its gradient would make \(\psi\ne0\).

## The first three weights are exact

For a momentum-independent two-form coefficient \(z\), the map \(z\mapsto(C_{e^a}z)_{a=0}^{10}\) is injective. This is a coefficient identity, not a claim about testing arbitrary polynomials at finitely many momenta. Let \(I_a=\iota_{(e^a)^\sharp}\), \(g_a=\eta_{aa}\), \(s=T^2 z\), \(u=Tz\). The Clifford identities give
\[
 C_a=2I_a z-2\Gamma^a u+ e^a\wedge s,\quad
 s=\tfrac19\sum_a g_a I_a C_a,\quad
 u_a=\tfrac12(g_a\Gamma^a s-\Gamma^a I_a C_a).
\]
Recover \(I_a z=\frac12(C_a+2\Gamma^a u-e^a\wedge s)\) and then \(z=\frac12\sum_a g_a e^a\wedge I_a z\). The script checks this left inverse on all 1,760 basis columns and all axes in the pinned Clifford convention.

The inverse eliminates every possible \(Z\) coefficient at \(n=0,1\), and the exterior \(D^2\) coefficients at \(n=2\). Different PBW exterior words and momentum degrees do not mix in the linear pencil \(C_p\). The remaining \(n=2\) possibility is \(Z=\sum_a p_a z_a\). The \(A_U\) equation then requires \(W(P_0+P_1)J^{-1}z_a=0\) for each \(a\): the free Clifford-wedge spinor slot is the one-\(D\) label before contraction. \(W\) is injective on two-forms, as \((TW-7I)(TW-16I)(TW-27I)=0\). Only the \(W^2\chi\) trace band remains. On that band \(C_p W^2\chi=T^2 W^2(p\chi)\); both that one-form Clifford operator and multiplication by the central \(p\) column are injective. Thus \(Z=0\) at all three weights after subtracting ordinary gauges.

| \(w(\mathcal U)\) | Kernel dimension | Gauge columns accounting for it |
|---:|---:|---|
| 0 | 32 | Constant spinor parameter |
| 1 | 1,079 | Constant two-form parameter and one-\(D\) spinor parameter |
| 2 | 17,984 | One-\(D\) two-form parameter and weight-two spinor parameter |

At these weights \(w(B)\le1\), whereas \(p\wedge\lambda\) has weight at least two. The two parameters are thus injective and independent, as can also be seen in their two distinct literal target gradients. This establishes equality of kernel and image on these entire weights.

## An all-order obstruction to completeness of the ordinary K

The same \(K\) cannot span the entire curvature kernel. One can prove this in pure \(\mathcal U\) without computing a huge weighted matrix.

Let \(P=\slashed p\), \(I=\iota_{p^\sharp}\), \(E=p\wedge\) and \(q=p^2\). On spinor two-forms, \(C_p=2I-2PT+ET^2\). The relations \(TP+PT=2I\), \(TE+ET=P\), \(IE+EI=q\), and \(TI+IT=0\) give
\[
 (PT-3I)C_p=0.
\]
The one-form to spinor map \(PT-3I\) is surjective over \(\mathbf Q(i)(p)\): at \(p=e^0\) it sends \(e^0\chi\) to \(2\chi\). Therefore \(C_p\) has rank at most \(352-32=320\) over the fraction field. The independent replay checks all 116,160 diagonal and polarized quadratic coefficient vectors of the composition, and computes rank 320 at \(p=e^0\) over the rationals. Thus the generic rank is exactly 320. The \(C_p\) conditions act separately on every PBW coefficient.

Already the subspace \(Z\) with **exactly three exterior \(D\)'s** gives a finite count in this fraction field. The \(C_p\)-kernel dimension there is at least \(1440\binom{32}{3}=7,142,400\). Acting with the one-\(D\) \(A_U\) imposes at most \(165[\binom{32}{4}+\binom{32}{2}]=6,015,240\) conditions, because left multiplying an ordered three-\(D\) word gives only exterior degrees four and two. At least 1,127,160 independent directions therefore satisfy \(A=\psi=0\).

An ordinary gauge in this space must have \(Z=\nabla B\) and \(p\wedge B=0\). Choose a constant linear combination \(\nabla_\alpha\) with \(\nabla_\alpha^2\) a nonzero linear polynomial in \(p\); one exists by the nonzero symmetric translation anticommutator. Applying \(\nabla_\alpha\) to the corresponding spinor component of \(Z\) recovers \(\nabla_\alpha^2 B\). Hence \(B\) has even exterior degree at most four. For each exterior word \(\ker(p\wedge:\Lambda^2\to\Lambda^3)\) has dimension ten over the fraction field. The gauge image can therefore consume at most \(10[1+\binom{32}{2}+\binom{32}{4}]=364,570\) dimensions. This leaves **at least 762,590 independent nongauge directions** over the fraction field in this restricted, three-\(D\) calculation. If one permits all exterior degrees, the corresponding uniform lower bound is \(1265\cdot 2^{32}\) over the fraction field: at least \(1760-165-320-10=1265\) per PBW basis dimension. These are lower bounds, not exact dimensions and not counts of physical polarizations.

Every fraction-field witness can be cleared to a polynomial witness by central multiplication. A nonzero class modulo the fraction-field gauge image remains outside the polynomial gauge image. Since the equations are homogeneous, at least one homogeneous component of such a polynomial witness is also outside the gauge image. The proof does not identify the first failure weight or produce the generators. Thus the displayed \(K\) is complete at the first three weights but definitely incomplete as a gauge presentation of the all-order \(F\)-kernel. The appropriate next input for an all-order presentation is the residual system \((A_U J^{-1},C_p)\) modulo \(\nabla(\ker(p\wedge))\), not another replay of \(FK=0\). Alternatively retaining the two primitive *potentials* as extra readouts would change the tested quotient, not repair this \(F\).

## The mismatch survives even after removing source redefinitions

The extra kernel is not all an artifact of the source map forgetting some input. In the same gauge \(A=\psi=0\), the full extracted potentials vanish exactly when \(p\wedge Z=0\). Indeed \(\mathcal T=-p\wedge Z=U_3+WU_2\) there, with a direct primitive decomposition. Both potentials are preserved by the displayed ordinary gauges.

Repeat the count with exactly four exterior \(D\)'s. There are at least \(1440\binom{32}{4}=51,782,400\) dimensions after \(C_p\), and \(A_U\) imposes at most \(165[\binom{32}{5}+\binom{32}{3}]=34,045,440\) conditions. The space with \(p\wedge Z=0\) has dimension at most \(320\binom{32}{4}=11,507,200\), even before imposing \(A_U\). The quotient therefore contains at least **6,229,760 independent nonzero primitive potentials with identically zero curvature**, over the fraction field and in this exterior degree alone. This survives quotienting by both the ordinary gauges and the exact kernel of the full potential extraction. These are nonzero auxiliary potentials, not additional Einstein, three-form or Rarita propagating polarizations. They delineate a concrete choice for the enlarged construction: keep these primitive potentials in the target, or supply an additional quotient/equation that removes their flat classes and verify its supersymmetric descent.

## Replay

The [receipt](../results/fk_eq40_20261031/physical-fk-pure-primitive-source-20261119/combined-lowest-gauge-kernel.json) binds the native metric and Clifford fixtures and the independent exact arithmetic checks. The all-order statement uses the counting and polynomial identities above, not an extrapolation of that coefficient replay. The fixed 77-column result and the missing frozen physical target keep their original scope.
