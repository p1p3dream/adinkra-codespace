# The lower pure PBW quadratic strict-flat three-form target

20 November 2026. The quadratic strict-flat three-form target on the reduced polynomial null shell is zero in **every pure PBW degree 0 through 27** in characteristic zero. The degree-27 calculation, exterior contraction, and the radical determinant line give the result, including the exceptional longitudinal degree 16. This does not exclude higher momentum degrees or mixtures of exterior grades. It does not construct or modify the regular independent frozen \(K\).

## Exact PBW27 calculation

The constant quadratic donor is \(\Lambda^3 V\otimes\Lambda^5 S\), of dimension **33,227,040**. Its exact highest-weight inventory has **35** dominant sectors. Rational highest-root and projected trace calculations give zero strict kernel in the first **26** sectors. The other nine attain full column rank at both 257 and 269.

Let \(B\) be a donor highest-weight vector, \(T\) the Clifford trace on one selected spinor slot with the other slots retained as alternating spectators, and \(J\) the spinor injection into the two-form-spinor band. The identity \(T^2J=\lambda I\), with a checked nonzero integer \(\lambda\), makes the projected trace equation equivalent to
\[
E_i B=0\quad(1\leq i\leq 5),\qquad T(B)-J(X)=0.
\]
The auxiliary \(X\) is unique when it exists; adding it cannot create kernel directions. Every nonzero Clifford and injection entry individually preserves the weight bookkeeping used to restrict \(X\) to the same total weight. The combined system avoids constructing a dense exact highest-weight basis. Full column rank modulo an admissible prime proves the characteristic-zero exclusion; rank deficiency alone would not have done so.

The combined staging agrees with the earlier PBW28 rational classification in **14** controls, including its nonzero highest line. The nine PBW27 matrices have at most **69,785** columns and **1,280,223** signed entries. Both field replays reach full column rank using separate reductions and different sparse-to-CUDA handoff sizes. The [exact seal](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat27-quadratic-target-20261120/exact.json) binds all 35 sectors and all nine signed matrix digests. One full field rank per sector suffices; the second is a holdout.

## Exterior contraction gives the lower pure grades

Let \(K_h\) be the constant slot kernel for a donor in \(\Lambda^3 V\otimes\Lambda^h S\). Write \(M\) for the fixed projected trace on the selected slot, and \(L_h=(M\otimes 1)\iota_{\mathrm{alt},h}\) for the map selecting one slot and retaining its alternating spectators. For \(\ell\in S^*\), exterior contraction anticommutes with selecting a slot:
\[
L_{h-1}((1\otimes\iota_\ell)B)=-(1\otimes\iota_\ell)L_h(B).
\]
Thus \((1\otimes\iota_\ell)K_h\subseteq K_{h-1}\). Any nonzero exterior tensor of degree \(h\geq5\) admits \(h-5\) successive contractions giving a nonzero degree-five tensor. Choose one nonzero basis coefficient and contract along a subset of its indices. The resulting basis coefficient cannot be canceled by a different term. Since the exact calculation gives \(K_5=0\), it follows that \(K_h=0\) for every \(h\geq5\).

For pure \(g=32-h\neq 16\), the [homogeneous longitudinal argument and polynomial Koszul identity](physical-fk-frozen-flat31-quadratic-target-20261119.md#why-the-longitudinal-component-vanishes) give \(A=p\wedge\iota_p B\) with constant donor \(B\) at quadratic order. The [selected-slot reduction](physical-fk-frozen-flat30-quadratic-target-20261119.md#reduction-to-two-spinor-slots) identifies flatness with \(B\in K_h\). This settles \(g=0,\dots,15\) and \(g=17,\dots,27\).

## The exceptional longitudinal degree 16

At nonzero null \(p\), write \(A=p\wedge(C+n\wedge b)\) with \(p\cdot n=1\) and \(C,b\) transverse. The [literal radical equation](physical-fk-frozen-null-flat-matter-kernel-20261119.md#exact-reduction-at-every-radical-degree) forces every coefficient of \(b\) to contain all 16 radical factors. In pure PBW degree 16 there are no factors left over, so
\[
\iota_p A=-p\wedge b\ \in\ \Lambda^2 V\otimes\det R_p ,
\]
where \(R_p\) is the rank-16 radical of the Clifford form. This condition on \(\iota_p A\) does not depend on \(n\).

On the complex projective null quadric, \(R\) is identified with \(\ker\Gamma(p)\) in the trivial spinor bundle by the fixed spin pairing. The null Clifford identity and a complementary \(n\) give \(\operatorname{im}\Gamma(p)=\ker\Gamma(p)\): if \(\Gamma(p)x=0\), then \(x=\Gamma(p)\Gamma(n)x/2\). The homogeneous map therefore gives
\[
0\longrightarrow R(-1)\longrightarrow S(-1)\xrightarrow{\Gamma(p)}R\longrightarrow0,\qquad
(\det R)^2\simeq\mathcal O(-16).
\]
On every projective line in the quadric, \(\det R\) has degree \(-8\). A momentum-degree-\(d\) polynomial gives \(\iota_p A\) along such a line as a section of the constant vector space \(\Lambda^2 V\) tensored with \(\mathcal O(d+1-8)\). It vanishes for \(d\leq6\). Every point of the quadric lies on a projective line in it, because \(p^\perp/\langle p\rangle\) contains a nonzero null vector. Hence \(\iota_p A\) vanishes on the full reduced cone, not just at selected momenta.

At \(d=2\), \(A=p\wedge\iota_p B\) again follows from the two Koszul conditions. With \(b=0\), the literal equation \(P\,T_9(\nabla C)=0\) gives the same selected-slot condition, now at \(h=16\), without a longitudinal cancellation term. It requires \(B\in K_{16}=0\). Separately, the line argument excludes a pure degree-16 longitudinal term through momentum degree six without claiming tangential vanishing beyond degree two.

[Exact classification, independent controls, and staged operands](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-flat27-quadratic-target-20261120/).
