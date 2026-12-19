# Count-five first normal truncates to degree two in the axis

Use the common signed raw coefficient frame of the curve. In the inverse-coordinate transition on each lambda or theta letter the radical and active rows are
$$
 x_r\mapsto s^{-1}(x_r+\epsilon A(v)x_a),\qquad
 x_a\mapsto s^{-1}(x_a-\epsilon\delta A(v)x_r),
 \qquad s^2=1-2\delta.
$$
Here ε=±1, and upper/lower maps carry their literal signs if the two raw blocks use different basis matrices. A radical letter sent to an active letter decreases the combined radical count by 1 and costs no δ; an active letter sent to a radical letter increases it by 1 and costs δ. Count lambda and the **raw theta letters** jointly, not native hole labels before conversion. Use the ordinary commuting substitution on the four lambda slots and the left-to-right wedge substitution on theta slots. Repeated lambdas contribute with their literal multiplicities, not divided powers; re-sort each theta word into the archived order with its exterior sign, discarding repeated theta labels.

Suppose the complete input in this frame, after the active unit inclusion, has raw terms δ^k F_k of combined radical count 5+2k, and the fixed output test only receives count 5. If d is the number of down substitutions, u the number of up substitutions, and n the additional normal order from scalar prefactors, then
$$
 d-u=2k,\qquad k+u+n=1 .
$$
Every exponent is nonnegative. The only cases are (k,d,u,n)=(1,2,0,0), (0,1,1,0), and (0,0,0,1). At constant order only no substitutions survive. Thus the *first* normal orbit integrand has a constant term and a homogeneous quadratic term in v. This holds through the full ordinary left trace because each term is linear and the active insertions must be in the fixed frame and preserve combined radical count. If an insertion has extra normal terms not satisfying the count law after expansion, or the detector moves with δ, account for that separately; the selection law is on the actual raw input and fixed raw detector, not an arbitrary native compression.

## Exact operator version

Write D_v and U_v for even slot derivations of the mixed symmetric/exterior algebra: D_v replaces a radical generator by +A(v)x_a; U_v replaces an active generator by −A(v)x_r. Their scalar block matrices on the column of coordinate functions are H_v (upper only) and J_v (lower only), respectively; the minus is part of J_v. Denote the derivation from a single-letter matrix B by d_B. For a monomial of theta degree h, let Euler E act by 4+h. Expanding each inverse coordinate once and using s^{−(4+h)}=1+(4+h)δ+O(δ²), the signed count-five first coefficient is
$$
 [\delta^1]_{\mathrm{count}\,5},T_\epsilon(\delta)F
  = E F_0
    +\tfrac12\big(D_v U_v+U_v D_v-d_{H_vJ_v+J_vH_v}\big)F_0
    +\tfrac12D_v^2F_1 .
$$
In the mixed term the single-letter correction removes both derivation compositions acting on the same original slot: a literal linear substitution cannot replace the same slot twice. In the last term there is no correction since H_v²=0. This gives the same signs as selecting one +A down and one −A up on distinct slots, or two +A downs on two radical slots. A derivation is even, so there is no added Leibniz sign beyond the exterior reordering of actual generator substitutions. In the square convention A(v)²=−2I on the signed unit axis, H_vJ_v+J_vH_v=2I, so the Euler term cancels the single-slot correction. Keep the uncombined expression for other coordinate normalizations or varying radius. The two rails have the same formal operator because each retained angular term has ε², but their authentic F_0,F_1 coefficients, phase dictionary, detector and opposite graded adjoint may differ. Momentum reversal preserves the geometric δ; if using the archived z_fixed=−δ convention, convert input order-one data and equation rephasing before applying the formula. This is not a claim that the two measured jets agree.

## Nine-direction consequence

Use the proved ordinary left trace and compatible compact frames. An invariant scalar trace then averages this constant-plus-quadratic expression exactly by taking the mean on nine vector-space orthonormal axes of the **actual radius**: for homogeneous quadratic f with metric g, use (R²/9) Σ f(e_i), orthonormal e_i of squared length one, and keep the constant unchanged. Equivalently average the full expression at R e_i. Over a nonsplit coordinate presentation use the equivalent g-inverse contraction; no Euclidean identification of null labels is implied. The usual ± pairs are unnecessary because odd degree vanishes identically in this coefficient. This removes the degree-36 angular bound for this target only. To use the shortcut, bind the post-embedding count law and the exact count-five detector; no seed, bracket, rank or physical coefficients were read.
