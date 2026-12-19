# Test the bracket, not just each charge

The [spinor-input calculation](p05_full32_cartan_spinor_input_homotopies-20261203.md) now provides actual compatible homotopies H_i on both spinor slots, in addition to the [vector-slot homotopies](p05_full32_cartan_two_pair_chain_gate-20261203.md). Use the same trait, gamma normalization, presentations and cochains. The remaining issue is simultaneous compatibility.

## The relative bracket is already not strict

For the relative two-pair presentation L write L_ij=A_i B_j + A_j B_i − 2 h_ij Id on the trace spinor U. The bracket defect on the two spinor slots is δ L_ij; on both vector slots it is zero. Define K_ij(eχ)=L_ij sχ with K zero elsewhere. The relative bracket equals 2δh_ij Id + dK_ij+K_ij d. This is an exact homotopy formula, not strict equality.

There is a cheap nonzero check: contract with h^ij, without averaging. On the 9-dimensional vector the contracted symmetrized return equals 32 Id. Cyclicity of trace therefore gives 32×9 for the trace of the contracted forward-return on the 16-spinor. This compact invariant endomorphism is scalar, hence equals 18 Id, and h^ij L_ij = −14 Id. So even the contracted bracket is not strict with the given matrices. Testing just vector slots would miss it.

## Compatibility with the actual presentation map

If R_i f−f q_i=dH_i−H_i d, then
[
 O_{ij}=fK_{ij}−R_i H_j−R_j H_i+H_i q_j+H_j q_i
]
satisfies dO+Od=0. To see this, apply the differential to the last four terms: the mixed R_i f q_j terms cancel, leaving {R_i,R_j}f−f{q_i,q_j}. The fK term cancels the relative bracket defect.

A second homotopy for fixed data requires O=dJ−Jd, on both slots. There is a low-degree exact test for each scalar parameter-to-field arrow ds=a e, with a either δ or δ². Find a regular ghost-zero cochain J(s) solving dJ(s)=O(s) modulo a. Then J(e)=(dJ(s)−O(s))/a is regular and dJ(e)=O(e), since dO(s)=−a O(e) and the target cochains are torsion-free. This condition is necessary as well as sufficient for that choice of O. Keep leading primitive freedoms. A failure for specific H_i or specific K_ij is not automatically an invariant obstruction. Conversely, if all pairs are needed, passing the scalar contraction alone is insufficient: the vector and four-form components of the symmetric spinor pair remain.

Even a full cochain homotopy can include a term Kd on fields. If d there is an equation of motion, using d=0 to discard that term would be on-shell closure. For an off-shell claim, exhibit a genuine gauge variation for the bracket residual on arbitrary fields, or change the construction and its declared notion of closure.

## Scalar pass and a direct test for the remaining pair types

The [scalar certificate](p05_full32_cartan_scalar_pair_coherence-20261203.md) supplies the second homotopy on both vector and spinor fields and parameters, using the original choices of H. It cancels the nonzero scalar defect up to homotopy; it does not make the relative free-slot bracket strictly zero. Symmetric charge pairs have dimension 136. Besides the compact scalar there are the vector (9) and four-form (126) channels.

A large orbit rank computation is not necessary just to decide whether a *given* ghost-one cochain b is d₀g. Cartan coefficients in degree one have no relations, so b is literally linear in the spinor λ. At ghost zero g is independent of λ. Extract the coefficients b_u, b_v on any opposite active Witt labels with nonzero Clifford pairing κ={D_u,D_v} in the differential convention. If b=d₀g then g=(D_v b_u + D_u b_v)/κ. Thus there is at most one g; test the candidate by the complete cochain identity. Extract the two actual polynomial coefficients (or use genuine equivariance to recover them); do not treat a value at an arbitrary non-Cartan point as a separating test in higher degree.

Use this on the parameter defect modulo δ for the spinor, and modulo δ² for the vector: solve for g₀, then for the vector test O(s)₁−Dg₀ before dividing by δ² to recover the field homotopy. With exact compact equivariance one highest-weight pair vector in each remaining irreducible channel suffices if every input component is included. Failure of the candidate decides that fixed defect only; earlier first-homotopy and bracket-homotopy choices must be addressed before excluding the construction.
