# Covariant projector obstruction beyond the two specified wave blocks

2 December 2026. The known \(16|16\) wave summands can be selected by charge projectors on solutions. Neither those two projectors nor **any other nontrivial charge-compatible wave splitting** extends to a regular five-dimensional covariant endomorphism of the unchanged signed old gauge/Euler complex along the same tilt. The new test uses the old **one-form** isotypic projection and a complete four-dimensional Clifford multiplicity calculation. It does not recalculate the separate external two-form projection ranks.

## A necessary condition on regular covariant lifts

At \(p_7=0\), the timelike ordinary boson gauge quotient has eight scalar copies, six spatial vector copies and two spatial two-form copies. These are distinct external \(\operatorname{Spin}(4)\) types: \((1,1)\), \((2,2)\) and \((3,1)+(1,3)\), respectively. Constant internal mixing within a type is allowed. Any external-covariant endomorphism which descends through the old gauge must commute with projection \(V\) onto the **six one-form families together**, on the timelike quotient. The projector \(V\) comes from retaining raw tensor components with exactly one external index. It preserves the untilted gauge and restricts to the untilted wave quotient. The corresponding scalar projection \(S\) keeps zero external indices. The checker constructs both maps on the literal \(32\)-dimensional even wave, verifies that they are orthogonal idempotents in the algebraic sense, and does not compute the rank of a two-form readout.

Take the same timelike-to-null limit with \(p_0\ne0\). In the temporal coordinate chart the actual gauge ranks are constant; the chart uses no inverse wave operator. Consequently an endomorphism of the **old pre-Euler quotient** regular at the reference null point still commutes with \(V\) there. This is a necessary condition for arbitrary polynomial degree, not a fitted degree-zero ansatz. A map defined only on solutions, or singular on the chart before Euler reduction, need not obey it.

Now use the [fixed transport](p05_doublet_pair_transport-20261202.md) to put the real tilted null family in the common reference fibre \(P_*=e^0+e^1\). On that fibre the eight effective operators are the four active zeroth-order charges and the four active coefficients of the transverse charges divided by the tilt parameter. The other two quartets annihilate the whole signed wave. A continuous limit of a constant-rank invariant wave subspace at nonzero tilt is invariant under the rescaled eight operators at zero. For a regular projector this applies to its image: idempotency on waves fixes the rank locally, and one can take the gauge quotient and wave limit in the same chart. Commutation of the limiting projector with \(V\) makes its image \(V\)-stable. No requirement that its kernel be charge invariant is needed for the stronger obstruction below.

## Exact multiplicity calculation

Read the literal Euler kernels in temporal gauge, giving \(32|32\). Use the literal boson-to-fermion coefficient divided by its stored factor six and the literal reverse coefficient. There is no reconstruction of the two transported orbit bases. All 36 anticommutators of the reference and rescaled transverse charges agree with charge Gram \(8I_8\), and the inactive quartets vanish on the full wave.

For the four pairs define creation and annihilation operators
\[
 u_j=(Q_{2j}+iQ_{2j+1})/2,\qquad
 d_j=(Q_{2j}-iQ_{2j+1})/16.
\]
The common vacuum \(\ker d_0\cap\cdots\cap\ker d_3\) has parity dimensions \(0|4\). Its 16 ordered creation words give a nonsingular \(64\)-column Fock basis. The exact even charge endomorphism algebra is therefore \(\mathrm{Mat}_4(\mathbb C)\): an endomorphism on the four vacuum coordinates is repeated over the 16 Fock words.

The one-form condition \([X,V]=0\) gives rank **15** on these 16 unknowns. The \(15\times15\) minor in the receipt has determinant \(1/32768\); the scalar identity is in the kernel, so this leaves **only scalars**. For comparison \(S\) alone gives rank 12. This distinguishes the result from excluding just the two previously chosen projectors.

There is a stronger certificate not requiring a complementary invariant space. In the Fock basis, take every \(4\times4\) block coefficient of \(\operatorname{diag}(V,0)\) between two creation words. These coefficients together with identity already **linearly span \(\mathrm{Mat}_4\)**, with the recorded 16-column determinant \(729/2^{37}\). Any subspace invariant under the eight charges is a Fock module tensored with a subspace of the four-dimensional multiplicity space. Invariance under \(V\) forces that multiplicity subspace to be invariant under every block coefficient. The full matrix span allows only zero or all four dimensions. Thus there is no proper nonzero common image even if no condition is imposed on a complement.

## Distinguish other notions of splitting

* **Gauge/Euler alone do split.** The constant metric-only projection, zero on the form and fermion fields and with the corresponding metric gauge/equation maps, is a direct local split. Every literal bosonic Euler coefficient is block diagonal between metric and form. Its commutator with each effective charge on waves has rank 20. This positive control is not a supersymmetric splitting.
* **The two known \(16|16\) wave summands remain valid.** Their charge projectors cannot extend to the unchanged off-shell gauge quotient under the stated regularity and covariance. More generally, changing the basis of the four Clifford copies cannot repair the one-form obstruction.
* **Scope.** The result concerns nontrivial physical images on the complex signed \(+1\) sector, external five-dimensional covariance at zero tilt, the unchanged old gauge and Euler complex, and regular transport to the specified null point. It does not exclude splittings with no physical wave image, a larger field/gauge resolution, a projector mixing the two signed weights, a preferred external direction, or singular or discontinuous limits. It is not an eleven-dimensional off-shell irreducibility theorem.

[Exact receipt](p05_doublet_projector_commutant-20261202.json): 84496e1e1ac9be4e342428b1d51fb9e8ef885f50d951778a850098b666239983. Two runs matched byte-for-byte.

    PYTHONDONTWRITEBYTECODE=1 python3 scripts/offshell11/p05_doublet_projector_commutant.py
