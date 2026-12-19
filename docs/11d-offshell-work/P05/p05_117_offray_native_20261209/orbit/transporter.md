# Explicit compact transporter for the two signed preimages

Use actual SQPGATE1 integer matrices Γ, at byte offset 72, row-major signed little-endian i16. Put
$$
L=\Gamma_7\Gamma_8,\quad U=\Gamma_2\Gamma_3,\quad
M=\Gamma_3\Gamma_7,\quad N=\Gamma_2\Gamma_8.
$$
The units here are the literal archived Clifford products, without an extra Chevalley scaling. In the coordinate convention where raising/lowering producers take full Clifford words, the label pairs are respectively (7,8), (2,3), (3,7), (2,8), multiplying the second label first. Each is a compact root: it is a product of orthogonal transverse isotropic slashes, commutes with both longitudinal slashes, and squares to zero. Any normalized generator defined as a scalar multiple of this archived matrix must use the inverse scalar in its exponent. Use the full spin action in the desired representation, not this spin16 matrix applied to arbitrary marked descendants.

Let ε=+1 or −1 and h=1+2δ=2−s². Define
$$
g_\epsilon=(1+2\epsilon L)(1+\epsilon M)
  (1+\epsilon\delta U/h)(1-2\epsilon\delta N/h).
$$
Apply the rightmost factor first. On the radical and active halves respectively scale by 1/s and h/s **after** this spin transform. The outputs are exactly
$$
 (r+\epsilon A'a)/s,\qquad (a-\epsilon\delta A'r)/s .
$$
Thus the transporter exists rationally on sh≠0, not only geometrically, and covers both signs on the indicated normal neighborhood. At s=1 it is just the commuting root factors with parameters ε in M and 2ε in L, with no scaling. The earlier isolated tangent-rank pass at s=2 is consistent, but not needed.

To check signs, L e0=e12, M e7=−e11, U e31=−e19 and N e24=−e20. The two root pairs have cross-products zero in the raw spin chart. The upper factors fix r. The lower factors send a to itself and add a compensating component to (U−2N)a: explicitly (2L+M)(U−2N)a=−2a. Consequently g_ε a=(a+εδ(U−2N)a)/h. This proves both signs and the factor h/s. The Rust control checks identities using the affine polynomial h g_ε without division, at two integer arguments, equivalently all its coefficients.

For covariance, each bidegree (j,k) contributes s^{-j}(h/s)^k times the correctly signed compact action, with the source mark transported contragrediently where applicable. This supplies the explicit λ transporter only; the value on transported active / marked descendants still requires the actual representation binding. No slope, bracket, old rank, or physical evaluation was repeated.
