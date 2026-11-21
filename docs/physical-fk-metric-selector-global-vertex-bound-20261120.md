# The frozen metric selector bounds the graviton defect at the vertex

20 November 2026. Use the literal ordinary curls of the existing F/K
comparison. Impose the unchanged matter descendant and the additional
literal metric derivative selector, but do not impose the ordinary
Euler equations. Over any central coefficient module, including
nonuniform nilpotent momentum jets, the graviton then satisfies
\[
\mathfrak m^2 q\,\mathsf R(h)=0,\qquad q^2\mathsf R(h)=0,
\quad q=p^2,\quad \mathfrak m=(p_0,\ldots,p_{10}).
\]
The same identities hold for the linearized Einstein tensor, a constant
trace of \(\mathsf R(h)\). The powers here are upper bounds, not sharpness
claims. No coordinate of momentum is inverted.

## Polynomial proof

For fixed charge \(\alpha\), let \(L_a=(C\Gamma_a)_\alpha\),
\(B_{ab}=L_a\psi_b+L_b\psi_a\), and \(R_\psi=p\wedge\psi\).
The literal metric selector is
\(D_\alpha\mathsf R(h)+\kappa\mathsf R(B)=0\) for the pinned
nonzero \(\kappa\). The [double-curl identity](physical-fk-frozen-null-generator-line-lifts-20261119.md)
is
\[
\mathsf R(B)_{ab,cd}
   =(p_aL_b-p_bL_a)(R_\psi)_{cd}
    +(p_cL_d-p_dL_c)(R_\psi)_{ab}.
\]
Its coefficient in the gravitino curl is linear in the momenta.
The [unchanged descendant](physical-fk-unchanged-descendant-vertex-support-20261119.md)
already gives \(\mathfrak m^2qR_\psi=0\). Therefore for every \(a\)
and \(\alpha\),
\[
D_\alpha(p_a q\,\mathsf R(h))=0.
\]
Pairwise anticommutators of the charges span all eleven momentum
operators, so each \(p_a q\,\mathsf R(h)\) is annihilated by every
momentum as well as every charge. This proves the first bound and,
since \(q\in\mathfrak m^2\), the second. The argument uses identities
of operators and works on nonflat coefficient modules. The
unchanged descendant's separate bound \(\mathfrak m^3qG_4=0\) still
applies to the four-form.

If the Rarita Euler row is separately imposed, the conclusion
strengthens: \(qR_\psi=0\), and \(q\mathsf R(h)\) and \(qG_4\)
are each killed by every charge and momentum. Indeed, writing
\(X=TR_\psi\) for Clifford trace, the Euler row is proportional
to \(WTX-2X\). Applying \(T\) gives \(9TX=0\), so \(X=0\).
The literal curl identity \(\slashed p R_\psi=p\wedge X\) then
gives \(qR_\psi=0\). Now apply the original descendant and the
selector to the two \(q\)-multiplied bosonic curvatures. This does
not say either bosonic curvature defect vanishes at the vertex
without its own Euler condition.

## Replay and scope

The [independent coefficient replay](../scripts/fk/verify_metric_selector_global_vertex_bound.py)
reconstructs the symmetric gamma metric response and its ordinary
Riemann, and compares it with the two terms in the double-curl formula
in the pinned convention. The eleven single-coordinate and 55
paired-coordinate evaluations determine all 66 commuting quadratic
coefficients exactly. This checks 23,232 input columns and 722,400
nonzero response entries; all 22,880 nonzero columns reject the
swapped-pair sign mutation. The translation rows have exact rank
eleven in the same gamma basis. The [receipt](../results/fk_eq40_20261031/physical-fk-metric-selector-global-vertex-20261120/sealed.json)
binds the earlier global spinor support certificate and both selector
replays.

This extends the metric-selector implication from the smooth cone
and symbolic momentum lines to a global vertex bound. It assumes
the additional selector, does not derive it from the frozen source,
and does not construct the missing regular off-shell gauge arrow.
