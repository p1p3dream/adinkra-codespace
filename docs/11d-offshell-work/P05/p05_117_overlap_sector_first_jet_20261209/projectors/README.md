# Marked projectors on the normalized left Fock masks

Read the actual 128 PBW columns and their duals in the signed marked trace bridge 0f6d44b813af3732d85f8192c930a841551656a45b91cd51d738ba1c023425f9. For each even sector take the sum of the outer products of a column with its own dual. Their sum is checked equal to the complete even-mask projector, so the 128 complement is the odd-mask projector. Sector identification uses the archived bridge's genuine compact lowering and dual frame, not a new rank or Casimir scan.

Exact Rust verifies all 128² cross-dual entries, full idempotence and pairwise orthogonality (nine products), and traces 44, 84, 128. It rejects a negated 44 diagonal pivot and an injected 44 direction in P84. The matrices have 248, 272, and 128 nonzero entries in normalized left masks, respectively. No old jet or physical control was run.

JSON entries [out_mask,in_mask,num,den] mean literally P[out,in]; the normalized sector trace on T is the sum of P[in,out] T[out,in] divided by the named dimension. No additional Fock parity or charge rephasing is implicit in this matrix application.
