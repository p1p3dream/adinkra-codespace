# A nonzero transverse Ward residue on the actual marked 117

**Result.** On the pinned nonzero-null normal trait, allowing the constant phase extension of the [opposite frame](../../../p05_117_kinetic_test_20261209/frame/README.md), there is a regular reciprocal comparison on the **actual matched pair** with all 32 charge identities, transverse Spin(9), and nonzero induced physical first normal. It may be chosen generically nondegenerate. This is not a kinetic solution with just the 256: nonzero response forces at least 512 null directions in the kinetic symbol by the [prior corank theorem](../../../p05_117_kinetic_test_20261209/README.md). It does not change the 256 in the equation kernel.

For the full generic little group, the marked coefficient is nonzero on a specific line of forms. The remaining integrality question on this line reduces to **one possible simple pole on a different 38-dimensional test space**. [Exact criterion](FULL.md). No determinant replay or new physical sample is used.

## Inputs that make the difference

Write δ=−p²/4, t²=δ. Identify the field lattice with its image F=DE in the saturated equation lattice S, suspending the equation parity so that D is even. Transport the opposite trait by the actual g=iT, with T positive on the active labels and negative on radical labels. In particular g² is physical parity. Use the [actual count scaling and rank-49 deduction](../ambient/README.md) on S. Strip off the active 256 via regular matrix units. The radical reference Clifford simple is X ⊕ Y with X=128, Y=44+84. The commuting multiplicity has two transverse halves M₋ and M₊, each 128+432. Subscripts here are eigenvalues of the integral reflection R, **not** momentum signs or geometric sheets. Thus:

| Block | Raw count | floor in S | floor in F |
|---|---|---:|---:|
| X ⊗ M₋ | odd | −5 | −3 |
| Y ⊗ M₋ | even | −4 | −4 |
| X ⊗ M₊ | even | −4 | −4 |
| Y ⊗ M₊ | odd | −5 | −5 |

A floor is a lower bound on the exponent n in T_t Σ tⁿ z_n, where T_t multiplies count j by tʲ. It need not be sharp. For vectors defined over the original DVR the exponent has the raw-count parity. This follows by extracting the reference vector with T_t inverse. These blocks are integral projections because raw reflection, corrected transverse center and their product R preserve S and F. The plus half has S=F.

* On X ⊗ M₋ every coefficient with n<−3 is killed by the entire raw count-three map, hence is a scalar multiple of the actual marked v. Its nonzero count-five coefficient kills exponents below −5. A nonzero term at −5 has nonzero ordinary read and cannot belong to F. Use the parity of n. The integral equation e=t⁻⁵T_t v represents the mark and δe belongs to F. This is the [archived exact kernel](../ambient/AUDIT.md), not an assumption that one sampled point detects everything.
* Each radical charge acts in the scaled frame by t times the reference gamma, interchanging X and Y at fixed M. On Y ⊗ M₋ a term below −4 would therefore have all sixteen gamma images in the single line of v. A nonzero vector cannot have this property: the kernel on the label space would have codimension at most one, yet every nonisotropic label acts invertibly. A totally isotropic subspace has dimension at most eight.
* On X ⊗ M₊ the corrected mixed infinitesimal rotations act by t times the reference mixed generators on multiplicity, carrying M₊ to M₋. They preserve the lattice before removing t: the geometric infinitesimal rotation uses the unnormalized normal of square proportional to δ. On charge labels it sends active to radical and radical to δ times active. Its Clifford implementer uses active-radical products with unit denominators, so the correction is integral too. Equivalently conjugate the normal frame by the boost for T_t: the normal vector has a single factor t. The geometric action preserves the saturated cap, and the implementer preserves it by charge stability. Raw reflection negates the mixed operator. A nonisotropic mixed direction gives a semisimple plane generator with no zero weight in either spinorial 560 (all doubled plane weights are odd). Applying the preceding line argument with nine directions excludes n<−4. See the [mixed generator model](../ambient/AUDIT.md) and [count conventions](../../../p05_117_selected_odd_shared_matrix_20261208.md); no old numerical pole coefficient is used.
* Applying one radical charge to Y ⊗ M₊ now gives the last bound. No vanishing of the possible −5 space is inferred.

The first two rows alone suffice on the marked half. On the other half one may instead clear denominators without any floor estimate for the transverse existence claim.

## A pointed reference form

Use the [twisted same-sign convention](../../../p05_117_kinetic_test_20261209/generic/README.md). Write the active and radical factors as exterior oscillators on eight creators each. Use on each the symmetric Clifford metric C given by the top coefficient of reversal of the first word wedged with the second. Each generator is self-transpose for C. Let a,b be the two oscillator parities and s the shift to the physical field parity. On a fixed half define the bilinear B by multiplying the tensor of Clifford metrics and a symmetric transverse multiplicity metric by

    i^(a−b) (−1)^(ab+s(a+b)).

A generator changing a gives the ratio i(−1)^(s+a+b), one changing b gives −i(−1)^(s+a+b); the active parity operator in a radical charge is self-transpose. These are exactly B(Qx,y)=i(−1)^|x| B(x,Q(T label)y). C pairs equal parities, hence B is symmetric. The two chirality blocks are orthogonal. The same equation holds for the unnormalized t-scaled charges. This choice of oscillator basis need not be the native creator basis: the reference Clifford metric is intrinsic up to scale. All graded signs are checked in [ward.rs](ward.rs).

The marked v is the perfect Spin(9) coevaluation between X and the single 128 in M₋. Use its actual isomorphism X* → 128 to transport the **dual** X metric to that summand. Give the inequivalent 432 any invariant nondegenerate symmetric metric, and keep the summands orthogonal. They are self-dual orthogonal types (gamma-traceless summands of vector and bivector times the real transverse spinor). The contraction on v with itself, before the constant phase and active metric, is exactly tr(id_X)=128, not a norm inferred merely from cyclicity. For active components choose a dual pair, not necessarily two identical mask vectors. The active form is nondegenerate and the even physical subspace can be used.

## The regular comparison

In the constant reference frame use the symmetric form

    H = t⁸ B₋ ⊕ t¹⁰ B₊.

Here B₊ uses any nondegenerate transverse metric of the same construction on M₊. Pull back by T_t inverse on both arguments. Evaluate H on S × F, and on F × S for the reciprocal comparison. Its field Hessian is the restriction to F × F. The formula descends in the normal parameter: paired vectors in the same block have the same count parity, and every coefficient exponent in the pairing is even. All sums of the two floors plus the indicated exponent are nonnegative. Thus the two comparisons are regular, without assuming that the reference basis is an integral basis. The kinetic symmetry is ordinary symmetry in the g frame, i.e. graded reciprocity in opposite frames.

On the equation and field marks e,δe, the exponent is 8−5−3=0 and the coefficient is the nonzero pointed contraction above. Equivalently the field pairing of δe with its transported dual, divided by δ, has nonzero residue. Changing a lift has no effect by integrality and reciprocity. The two scales in H generally break the mixed rotations; this proves a transverse statement, not invariance under the full generic stabilizer. The free unit normalization of H is not an independent measurement of ordinary +2 or raw −4.

The match concerns a potentially degenerate kinetic comparison, not a strict off-shell irreducibility theorem, a global action, or an origin fibre. The 583 ordinary origin classes and 329273 matched-image defect are not counted in this test.
