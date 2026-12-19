# Ten-copy P04 correction with a local gauge lift

**Scoped theorem.** A second degree-(0,1) auxiliary correction cancels the
frozen P04 old-fermion defect and repairs the first fermionic gauge-descent
failure of the nine-copy witness. It adds one scalar bosonic auxiliary to the
previous six-irrep set. The ten copies have total bosonic dimension 2,387.
This is not closure on the auxiliaries or an off-shell supergravity action.

The exact 37-coordinate P04 equation, modulo the two archived gauge lifts,
has the rational coefficient matrices in
`results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json`.
Only seven of the 11 possible source irreps are active: scalar 1, exterior
11/55/165 with two copies each, and hooks 65/429/1430 with one copy each.
The added scalar uses the single product \(X_1Y_0\) with coefficient
\(-135/22\) in the archived order basis. The old-old equations and 534
selected unsymmetrized gauge rows have joint exact rational rank 46; the
augmented frozen column has the same rank. The selected rows were a discovery
screen, not the final gauge certificate.

The scalar repair is visible in the earlier six-irrep seven-row obstruction:
its exact separator evaluates to \(-1620\) on the frozen right-hand side and
\(+264\) on the added scalar \(X_1Y_0\) column. Multiplying that column by
\(-135/22\) gives \(-1620\), exactly the missing separator value. This
explains why the scalar evades that bounded six-irrep no-go; the full reference
test below is still required for complete gauge descent.

## Exhaustive nonnull reference test

At \(p=e_0\), the old gravitino gauge map is
\(K_\psi(e_0)\epsilon=e_0\otimes\epsilon\). For every 32 charge labels
\(\alpha\), every 32 labels \(\beta\), every 32 gauge spinors \(\epsilon\),
every ten transverse vector coordinates and every 32 output spinors, the
exact unsymmetrized value

\[
\pi_{\psi/\operatorname{im}K_\psi(e_0)}
Y_\alpha(e_0)X_\beta K_\psi(e_0)\epsilon
\]

vanishes. This is **10,485,760 exact zero cells**, not a random sample or
only the symmetric charge projection. The longitudinal output has 27,392
nonzero cells, so the result is gauge-valued rather than the zero map. A
one-coefficient scalar mutation creates a transverse output. The exact
reference receipt is
`results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_full_e0.json`.

## Global polynomial lift

The source and return maps are homogeneous Lorentz-equivariant polynomial
operators, with \(X\) degree zero, \(Y\) degree one, and \(K_\psi\) degree
one. Fix \(\alpha,\beta,\epsilon\), and write
\(M_u(p)=[Y_\alpha(p)X_\beta K_\psi(p)\epsilon]_u\), a homogeneous
quadratic polynomial. The complete reference test and covariance imply
\(p_uM_v-p_vM_u=0\) on the nonnull complex orbit, hence identically as a
polynomial, including at null momentum. The auxiliary gauge map can be taken
as the polynomial image \(K_A=\operatorname{span}_\beta\operatorname{im}
(X_\beta K_\psi)\); the displayed identity shows its image under every
\(Y_\alpha\) lies in the old gravitino gauge image.

There is an **explicit local lift**, with no inverse momentum:

\[
L_{\alpha\beta}(p)\epsilon
=\frac1{12}\sum_{u=0}^{10}\frac{\partial M_u(p)}{\partial p_u},
\qquad
M_v(p)=p_vL_{\alpha\beta}(p)\epsilon.
\]

To verify the factor 12, differentiate
\(\sum_u\partial_{p_u}(p_uM_v-p_vM_u)=0\). The 11 coordinate derivatives
give \(11M_v\), Euler homogeneity gives \(2M_v\), and differentiating
\(p_v\) subtracts \(M_v\). Thus \(12M_v=p_v\sum_u\partial_{p_u}M_u\).
This is a degree-one polynomial gauge parameter and a global syzygy
certificate, not merely pointwise nonnull division by \(p^2\).

The covariance premise is typed: exterior-form maps use dual form indices;
the hook maps use the invariant metric/wedge/trace Young projection on
\(V^*\otimes\Lambda^kV^*\), and the return maps are Clifford products with
invariant contractions. The scalar form has a full boost covariance canary.
The corrected symmetric-traceless hook-65 canary now passes 11,264 source
and 139,392 return full (J_{01}) cases, plus 440 and 2,640 sampled cases
across all 55 generators. Its separate return-order-13 canary passes all
23,232 (J_{01}) cases and 440 all-generator samples. The seven tested
return words span the full three-dimensional return Hom space; the first
six alone span only two dimensions. The exact receipts are
`results/direct_splitting_p04_aux65_composition_20261031/variance_canary.json`
(SHA-256 `88bc123cd9914ed410d1441cf25ffa61643221a11d5d139014af414fd1ef2026`)
and `order13_standalone.json` in the same directory
(SHA-256 `db79efe8040528ea109aa27467a964248d09a49de38949d25ff256fcab7a9bd4`).
The independent dense hook-65 variance audit is
`results/direct_splitting_p04_aux65_composition_20261031/variance_independent_audit.json`
(SHA-256 `b7573be7456b0d3d05441d475e948d4a5cbced1df9c13e1c0ac6c507798823af`).
The independently audited exact full-reference test and the explicit
polynomial lift therefore support this scoped gauge-cycle theorem.

## Remaining gates

The gauge image \(K_A(e_0)\) has rank 352, while \(A\) has dimension 2,387.
The result above closes the **old-gravitino to auxiliary to old-gravitino
gauge cycle** for \(X,Y\). It does not prove that the auxiliary gauge module
is preserved by additional supercharge maps, that \(Q^2\) translates on
\(A\), that old-boson to auxiliary cross terms vanish, or that all 32 charges
close on an off-shell complex. The P03 generic-nonnull Clifford-size gate
still requires parity blocks in multiples of 32,768 for any finite strict
full-32 quotient.

The next block has a sharp size preflight. The minimal quotient \(A/K_A\)
has dimension \(2387-352=2035\), while the fixed old gravitino quotient has
dimension 320. Without new fermions, the \(A\)-to-\(A\) path through old
fermions has rank at most 320, so it cannot equal nonnull translation on all
2,035 classes. At least 1,715 additional fermionic quotient directions or
1,715 further auxiliary gauge/constraint ranks are needed before that block
can pass. Under strict full-32 closure, the stronger Clifford gate requires
much larger parity blocks. See
`results/direct_splitting_p04_aux_mixed_h3_20261031/next_block_rank.json`,
SHA-256 `7d20104933a7c9c7d1632e1e1425fd2f9002c68b7ca69dfbdb581abe2cca76d6`.
Its independent rank and scalar-channel audit is
`results/direct_splitting_p04_aux_mixed_h3_20261031/next_block_independent_audit.json`,
SHA-256 `2809898a883fcbf49191fcfef41da2b5edcc2ffd127b2673a7c41db467471995`.

Both off-diagonal old-boson/auxiliary blocks fail for this **uncompensated**
ten-copy module. In \(X_{(\alpha}U^{\rm old}_{\beta)}\), the pair \((0,0)\)
at \(p=e_0\) takes the independent old metric class \(h_{1,10}\) to the
transverse \(e_1\) coordinate of the form-11 \(X_0\) auxiliary copy. Its
stored `six_FB` two-order numerator is \(-6\), or \(-1\) after the required
single division by six. That target coordinate vanishes on the minimal
\(K_A\); the first-pair map has transverse rank ten at two primes. In the
reverse \(V^{\rm old}_{(\alpha}Y_{\beta)}\) block, a pure scalar auxiliary
class maps at pair \((0,0)\) to the independent old metric class \(h_{1,1}\)
with coefficient \(+270/11\) in the displayed two-order convention. The
pure scalar is not in \(K_A\), since its gauge projection is tied to the
injective hook-65 \(\Gamma_0\) pivot. These are bounded demands for new
compensating maps, enlarged gauge, or changed old laws, not a refutation of
all off-shell extensions. The two exact receipts are
`results/direct_splitting_p04_aux_mixed_h3_20261031/old_boson_cross_gate.json`
and `aux_to_old_boson_gate.json`; the independent joint audit is
`cross_blocks_independent_audit.json`, SHA-256
`d0d8eaade9ad0b48c35f63dbc1e25344a544fa606223ceffa3ac5c26a45f5806`.

## Exact artifacts

- Coefficient solution:
  `scripts/offshell11/p04_aux_all11_gauge_solution.py`, SHA-256
  `5cd70dedd28d5754b710c6d7c8984a3d5d7aebeb5cbe9574ea991f79e434e234`;
  `results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution.json`,
  SHA-256 `5080cb839c4b654bfeb12858cdc6886d67b2f48bd3253a3a3a02fdec1ea65158`.
- Exhaustive reference:
  `scripts/offshell11/p04_aux_all11_gauge_full_e0.py`, SHA-256
  `0baa6eb4688e101f6e24c2ca747612d7ce538cf94bbd7f5703fdb6a2f01e8ba5`;
  `results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_full_e0.json`,
  SHA-256 `cef9b1e8d38c51d90175a1721aab35a5c4aa9dabed4d50c4b5e683cd7a49d8aa`.
- Independent exact solution and full-reference audit:
  `results/direct_splitting_p04_aux_mixed_h3_20261031/all11_gauge_solution_independent_audit.json`,
  SHA-256 `27e350062301b48dd010f6c6ab47d1fcba89196df934e696832ab24fceedb24e`.
