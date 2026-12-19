# Four-form 330: two degree-ten scalar witnesses fail the first lift

**Scope.** This is a first-order, regular local momentum test for the strict four-form-330 source subject to the gamma-traceless vector-spinor equation (P_{320}D A_4=0). It excludes the span of two explicit degree-ten leading symbols, not every degree-ten symbol and not an off-shell construction.

The two leading sources each have 77 nonzero highest-copy coefficients and nonzero, linearly independent (j=2) scalar responses under (L_{330}=Gamma^{abcd}D_aD_bD_cD_d A_{abcd}). Each has a 68-term degree-twelve correction that solves every invariant first-lift equation at theta-eleven target grades (j=0,1,2,3). The source, scalar determinant and lower corrections are in [`theta10_j2_lift_scalar.json`](../results/direct_splitting_fourform330_d1_20261031/theta10_j2_lift_scalar.json), SHA `59d1d52aa844408c2e8e41744731cda65d004a84bb904a9394993d100ed71038`. The resulting (j=4) residuals are in [`theta12_j4_two_j2_witnesses.json`](../results/direct_splitting_fourform330_d1_20261031/theta12_j4_two_j2_witnesses.json), SHA `a4a249dd9012220a085e155c170a54c7a0b255312c047b46a18ef358ae4f2117`.

Use ten real type-16 invariant target functionals

\[
  \delta_r=\operatorname{Re}(u_r-u_{r+36}),\qquad r=0,\ldots,9,
\]

in the sealed (j=4) target basis. For each degree-twelve source branch (36,84_p,84_n,126) with radical degree (k=5), the two target rows in every pair are identical **at every pre-adjoint physical query key**. Hence δ annihilates the entire (k=5) source weight space, without choosing or reconstructing a highest-vector basis. Higher (k) cannot reach (j\leq4) under the degree-zero projected derivative.

The complete 249-column degree-twelve correction space with (k=0,1,2,3,4), projected to all 392 real target rows at (j=0,1,2,3) and these ten δ rows, has exact rank 193. Adjoining the two explicit leading-source momentum defects raises the rank successively to 194 and 195. Two rational left functionals annihilate every correction column and have defect-response determinant

\[
\frac{73047677087877387284162543616}{1349700815737339}\ne0.
\]

Consequently no nonzero linear combination of these **two displayed leading symbols** has a regular first momentum lift, even after arbitrary changes to its degree-twelve correction in all available (k=0,\ldots,5) invariant channels. Spin(9) averaging makes the invariant correction test necessary for any regular correction of an invariant leading source.

The exact columns, both duals, the all-key (k=5) identity, and the determinant are in [`theta12_j4_ten_pair_exact.json`](../results/direct_splitting_fourform330_d1_20261031/theta12_j4_ten_pair_exact.json), SHA `a377eff1f73102f9feb2ecc3deefc9f29063db3550711814f297ec66b1e7894d`. An [independent exact audit](../results/direct_splitting_fourform330_d1_20261031/theta12_j4_ten_pair_independent_audit_v1.json), SHA `8f9be59ec15b7f9b6730d5e91056e3abaca2028d8ff6ec182dfafd05a8091b39`, reassembles all 249 rational columns, verifies rank (193\to195), replays every paired query key in all four (k=5) branches, and checks both duals and the determinant.

**Open.** Other vectors in the 50-dimensional degree-ten (j=0..3)-compatible leading space may retain (j=2) scalar and pass this (j=4) test. Higher theta-leading sources, nonregular or pole corrections, (C_\sigma), intrinsic \(\widehat F\) scalar transfer, the physical quotient and full supersymmetry closure are not decided here.
