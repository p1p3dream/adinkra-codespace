# Two independent models for the count-three pullbacks

Run `sh run.sh` in this directory. Both Rust programs use checked arithmetic, read the archived signed tables and compare their outputs with the sealed logs. They do not generate new physical entries. The two models share the actual gamma, creator, GL4 and archived row conventions. They use different multiplicity models, normalizations, pivot orders and eliminations.

## Contract

The [ordered-product archive](../../../p05_117_gauge_complex_diagnostic_20261210/original/witness-tests/README.md) supplies the 22 matrix operators B_i, the 95-column tables decision-{prime}.tsv.gz, and the contracted channels. Use columns 0..21 = B_i v, 22 = w = M₀²v, 27..48 = B_i w, 49 and 50 = c_f and 51+2i,52+2i = B_i c_f in order f=0,15. The four intermediate number-operator columns are unnecessary. Here

    c_f = 2 Σ_{a=1..8} η_a q_f q(H_{0a} e_{15-f}) M_a M₀ v .

The compact frame is F₀ = γ₀, F_{2j+1},F_{2j+2} = γ_{j+2} ± γ_{j+7} for j = 0..3, using the stored signed matrix entries. Its squares are η = (1,1,-1,1,-1,1,-1,1,-1). H_{ab} has spin label matrix F_b F_a / 2, sending vector e_a to η_a e_b. The mixed labels use n F_a / 2 with n² = 4 at reference norm. M acts geometrically on the multiplicity, not on the left charge simple. The primary check compares the signed label actions to the literal bytes and the two contracted arrays to contract-channels.json. In the signed creator order (0,1,2,4,8,3,5,6) the complementary annihilator is 2h_i times contraction. B_i acts on the left; no extra division by 256 occurs after the raw spectator change of basis has been undone. See [column tracing](../extension/AUDIT.md).

The count parity projection to a single geometric sheet is faithful on odd tensors. The marked invariant line in X tensor the 560 is unique and the seed is nonzero. Replacing its normalization by one common unit in a model leaves operator coordinates unchanged. GL4 invariance of the contracted columns uses the opposite extreme characters of the two labels and the invariant compact contraction. The archived GL4 dimension 50 bounds the span from above. In particular, the model computations of coordinates can be performed over the rationals localized at either test prime: a unit coordinate minor supplies a basis, and the two Casimirs preserve the invariant span. Positive-characteristic representation theory is not being assumed.

## Model A: a gamma-traceless two-form spinor

[model.rs](model.rs) realizes a geometric 560 on two-form spinors. Use a last auxiliary axis 9 of norm -1, whose Clifford map from one chirality to the other is I and whose reverse is -I. The transverse Clifford maps are the 16 by 16 matrices F_a. Write L_a for the bivector F_a Γ₉ / 2 on this model, with vector action e₉ ↦ -e_a and e_a ↦ -η_a e₉. Since the actual normal has square 4, substituting n = 2i Γ₉ gives M_a M₀ = -4 L_a L₀, independent of the choice of sheet. With the integer generators multiplied by eight this is the factor -1/16. No imaginary field arithmetic is needed.

First find the invariant in X tensor 9 tensor 16. The trial polynomial on the 64-scaled compact Casimir has roots 64e for 1 ≤ e ≤ 55. It kills every nontrivial representation in characteristic zero: the weights are integral and the highest bound (3,1,1,1) has ordinary Casimir 42. A nonzero result at the test prime detects a nonzero rational invariant, and the program checks all compact generators. The vector-spinor z is gamma-traceless since X cannot couple to the spinor trace. Embed it by

    ψ_{b9} = 7 z_b,   ψ_{ab} = η_a F_a z_b - η_b F_b z_a.

Contraction gives zero by the Clifford relations (the transverse contraction gives 7 z_b, cancelled by the normal component). Check the trace and the 36 invariance equations, then trace again on each mixed product. Form the signed bank and compute C9 and C8 on the **whole** tensor including X, the two exterior indices and the spinor, with -Σ η_a η_b times squared generators. Both Casimirs here have the common factor 64.

The program selects a 50-column basis and 50 model addresses. Every original column and every Casimir image is reconstructed on its full support. All 131 by 91 archived entries satisfy the resulting coordinate relations on each prime. Only the 21 rows of raw count three enter the new test. The log records independent rows in insertion order; a suffix :0 appends C9 and :1 appends C8. Delete the first basis column for the determinant. The marked direction has nonzero first coordinate. A repeated row and a planted first-coordinate error are detected. [65521](model-65521.log) | [65537](model-65537.log)

## Model B: project to the 432 in 9 tensor X*

[independent.rs](independent.rs) instead uses the 128 + 432 decomposition. For a vector of matrices T_a in 9 tensor End(X), put

    K(T)_a = η_a Σ_b T_b J_ab,   P = (2K - 17)(2K - 8)(2K + 3)/448,

where J_ab lifts H_ab on X. K is the cross term (26 - C_total)/2 on 9 tensor X*. The vector product with X* gives 16,128,432,576 with 2K eigenvalues 17,8,1,-3 respectively. Thus P projects onto the 432. Write C for the chirality sign (-1)^popcount(mask & 225). The 128 part of w is D = 3I - 4 C8(X)/7. Indeed the normal plane weights in the gamma-traceless two-form spinor are ±1/2 and ±3/2, with the latter only on 56s (8v tensor an eight minus the gamma trace). Thus M₀² is -1 on the eights. Its 128-block average is -4(117/4 - 18)/9 = -5 by the difference of Casimirs. Reflection of the transverse axis together with the normal exchanges the two D4 chiralities and preserves the square. Hence the 56 diagonal is -39/7. The off-block is nonzero since -39/7 is neither allowed eigenvalue of M₀².

Up to common 432 scale the second part of w is P(e₀ tensor C). To see uniqueness, the vector tensor products with 128 and 432 share just 128 and 432 (add or subtract one orthogonal vector weight, or retain the weight). Thus there are two maps with two vector inputs. Both symmetric and alternating parts occur: project u wedge γ(w)x to gamma-traceless two-form spinors for a gamma-traceless vector-spinor x. Take x = k tensor s with k and l independent totally isotropic, Clifford-annihilating s, orthogonal to e₀. The values at (l,e₀) and (e₀,l) are respectively nonzero gamma-traceless and zero. The symmetric channel is therefore unique. At the repeated axis, Clifford multiplication on the spinor factor followed by vector-spinor projection agrees on the 56s with C up to overall sign; the vector index there is transverse to e₀, with no trace component. Any difference on the eights drops out since 432 has none. The implementation checks the projected sector directly.

Finally [H_{0a},M₀] = M_a and [M_a,M₀] = -4H_{0a}. On the marked tensor the multiplicity action of H_{0a} is the negative of the X action. Consequently the ordered mixed column has parts

    [J_{0a},D]/2 + 2 J_{0a},
    P(e_a tensor C / 2 + e₀ tensor J_{0a} C).

The arbitrary nonzero common scaling of the 432 cancels in all coordinate changes. This check uses reverse pivot selection, unscaled Casimirs, full-support image reduction, tests for commutation and annihilation of the invariant, and dual closure by total degree. It recovers dimensions 11, 33, 49, 49. [65521](independent-65521.log) | [65537](independent-65537.log)
