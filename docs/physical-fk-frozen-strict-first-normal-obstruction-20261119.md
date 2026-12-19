# A strict null matter gauge that fails at the first normal step

19 November 2026. The [normal pole bound](physical-fk-frozen-strict-normal-thickening-bound-20261119.md) excluded extending any visible strict matter gauge through order 11. The new calculation tests the first step \(q=p^2\) modulo \(q^2\). A specific flat three-form on the exact shell already fails there. It is in the frozen-source image on the reference null fibre.

## Exact correction space at first order

Use \(p(q)=p_*+q n_*/2\), \(p_*=e^0+e^1\), \(n_*=(-e^0+e^1)/2\), at fixed transverse frame. Let \(P_*,N\) be their Clifford slashes. In the pinned transported derivative basis, after removing the common \(\sqrt i\), the active generators square to 1 and the radical generators square to \(-q/4\). The latter act on the regular exterior coefficients by wedge minus \(q/4\) times contraction. The script checks both translation bracket matrices on all 1,024 spinor pairs.

At chart unit \(p\cdot n_*=1\), an ordinary closed three-form is \(p(q)\wedge(C+n_*\wedge b)\), with \(C,b\) transverse. Start with \(C=C_0\) in top radical degree, \(b=0\), and allow arbitrary first-order corrections \(qC_1,qb_1\). Let \(T_9,W_9\) be transverse Clifford trace and wedge, \(J=W_9T_9\) on spinor one-forms, and \(Y_A=T_9\nabla_{\mathrm{act}} C_0\). In a common normalization the strict potential is \((15-WT)T^2\nabla A_3\). At order \(q\), its transverse radical-spinor component in exterior degree 16 uniquely fixes the radical derivative of the degree-15 \(b_1\):
\[
X_{1R}=\frac{8I-J}{16}\,N Y_A .
\]
For example, the null radical-spinor operator on \(X_{1R}\) is \(6(5I-J)\), whereas the \(q\)-linear pure-\(C_0\) term in that same slot is \(-\tfrac32(10I-J)N Y_A\). Their cancellation gives the formula, using \(J^2=9J\). Each radical insertion from degree 15 selects its unique omitted radical label, so this determines \(b_{1,15}\) itself. Other \(b_1\) degrees cannot change the degree-15 active-spinor transverse equation.

After this correction the remaining first-order curl is the wedge of \(p_*\) with \(-3(10I-J)\) times
\[
R_{\rm first}=P_*T_9\nabla_{\rm contract}C_0
                 +(I-J)\nabla_{\rm act} b_{1,15}.
\]
Here \(\nabla_{\rm contract}\) denotes the \(q\)-linear radical contraction, including the factor \(-1/4\). The script independently constructs the literal \((15-WT)T^2\) readout and its \(q\)-linear curl and checks this equality, including the nontransverse component. Since \(10I-J\) is invertible, the last cancellation is precisely a degree-14 transverse \(\delta_{14}\) correction in the grade-15 output. Its exact matrix has 2,304 rows, 4,320 columns and rank 2,175. All 129 exact left annihilators are reconstructed and multiplied into the original integer matrix.

## A nonzero obstruction, not just a failed ansatz

Take \(C_0=e^2\wedge e^3\) times the full radical exterior volume and the identity active coefficient. It is flat at \(q=0\) by the exact socle calculation. The [new separator receipt](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-strict-first-normal-obstruction.json) exhibits a left annihilator in XOR sector zero whose pairing with the **constant active PBW coefficient** is **14**. It annihilates every grade-14 correction, so the necessary equation cannot be met. This excludes all first-normal strict flat lifts of that literal potential, not merely lifts with the same tensor shape.

Transverse \(\operatorname{Spin}(9)\) fixes the normal family, the radical volume and the active identity. The obstruction operator restricted to those constant active inputs is a nonzero intertwiner out of the irreducible transverse two-form. Consequently all 36 directions in that identity-coefficient subspace have zero lift kernel at the first step. The [exact frozen-source socle reach](physical-fk-frozen-null-socle-source-preimage-20261119.md#the-missing-socle-directions-become-reachable-with-lower-source-dependence) supplies every top transverse flat target at the reference momentum, so this is not just a potential that the frozen source never reaches.

The [ordered coefficient export](../results/fk_eq40_20261031/physical-dual-typed-first-local-gauge-20261119/frozen-strict-first-normal-obstruction-operator.json) gives the complete \(129\times36\) obstruction map over the active Clifford algebra for top transverse inputs. Left action has PBW degree at most two. The verifier checks the literal first-order curl on all 36 input forms before projection to those rows. For an arbitrary active coefficient, a first-normal flat lift exists at this potential level exactly when this operator annihilates it: the unique \(b_{1,15}\) has already been eliminated, and if the projection vanishes one can solve the degree-14 \(\delta_{14}\) equation. This does not assert that a potential-level lift necessarily has a lift to the original source.

The calculation does not yet give the active Clifford rank of that operator on all inputs, the first-order rank for lower exterior degrees, or the fate of the entire 6,400-dimensional split gauge image. It proves that some real frozen null gauge directions are confined to the reduced shell and supplies the complete small operator for the top-layer continuation.

The [complete active rank continuation](physical-fk-frozen-strict-first-normal-active-rank-20261119.md) now settles the top layer: it has zero lift kernel over the full regular active algebra. It excludes every nonzero shift in the attaining 6,400-dimensional split image already modulo \(q^2\).

To reproduce the receipt and coefficient export, build the existing FLINT adapter in scripts/fk/frozen_flat_a3_modrank.c against FLINT 3.6 and run scripts/fk/verify_frozen_strict_first_normal_obstruction.py with the results root, adapter path and the output and operator options. The replay verifies the integer left annihilators over characteristic zero and their archived hashes, independently of the finite-field discovery of those rows.
