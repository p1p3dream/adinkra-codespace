# Fifth projected polar identity: independent signed source test

No physical bracket or coefficient evaluator was run. Inputs are the pinned signed SQPGATE1 gamma matrices and pure grade-four Khat bank at Γ0. The axis is normalized to physical length; the ratio Khat/q equals the node-0 matrix K. Its off-diagonal [6,9] is −2 in the actual marked low-creator orientation. Set the unknown scalar b5 aside and work with coefficient R=2K, so multiplying all tested matrices by b5 gives the corresponding projected residual. This is not a read of b5.

Let q_i(δ)=q(Pe_i) on the alpha chart and q'_i(δ)=q((P+δB)e_i)/s on beta. Here B is the literal lower-left active block of Γ2−2Γ7, and s²=1−2δ. The checker independently reads B from signed raw gamma bytes and constructs q'_i=q_i+δn_i+…, with (n_i=q((P+B)e_i)). This includes active terms from 1/s; a frozen q'_1=B misses them. Null values of q and q' coincide.

## Polarized compatibility

For any even R(δ), put C_i=q'_i R−R q_i. Then
$$
 q'_i C_j+C_jq_i+q'_j C_i+C_iq_j
 =\{q'_i,q'_j\}R-R\{q_i,q_j\}.
$$
The cross terms cancel with the displayed ordinary order; no isolated swap signs are admissible. At leading order q'_0=q_0 and the Clifford polar bracket is scalar, so the result is zero. At the next order the right side is the scalar slope ({n_i,q_j}+{q_i,n_j}) times R. This is the projected polar identity, not an assertion that the transferred active q's already obey identical full nonnull Clifford laws. In the curved pencil the divided A slope accounts for this scalar. The program checks the polar matrix entries on every unordered label pair (diagonal included) and every in/out state, and separately verifies the scalar slope by applying the raw native CAR to literal charges.

With a fifth even residual δ⁵R, the constant-lift divided forward entries are δ⁴[q_i,R]+δ⁵ n_iR. For the reversed normalized edge, the change is (R_{rev}=-R+18δR+O(δ²)) after factoring δ⁵: both inverse diagonal units have first coefficient −9. Also interchange q and q'. Hence the reverse upper entries are
$$
 -δ^4[q_i,R]+δ^5(18[q_i,R]+R n_i).
$$
The scalar curvature difference changes sign, as does the leading reversed R, so the reverse first polar correction is the **same** scalar times R. The code tests both directions and rejects the wrong-side correction (18[q_i,R]-n_iR).

For the paired opposite label g⁻¹e_i, the archived phase is −i for active and +i for radical input. The opposite lower block B flips, so the radical correction also carries net −i. This applies to both the leading and first next charge coefficients in these common frames. Thus the polar pair has relative factor (−i)²=−1; treating the g-conjugate block with an unchanged label, or forgetting that square, fails. The test is of the physical paired label convention and does not compare arbitrary independently matched endpoint frames.

At raw label16=S0 the [out22,in24] entry of [S0,2K] is +4, reverse −4. The actual projected witness is therefore **4 b5** with the forward convention. The next-order verification concerns this constant-lift primitive, not an unknown strict fifth upper residual, which also receives the sixth even error under division by δ. No sixth-order data or physical b5 read is asserted.

Rebuild cargo build --release --offline and run the executable GAMMA_BINARY THIRD_KHAT_TSV. Hashes pinned internally.
