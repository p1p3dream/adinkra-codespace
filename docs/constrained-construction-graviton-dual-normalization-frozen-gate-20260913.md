# Frozen primitive graviton dual normalization

September 13, 2026. Tiny certificate using existing source arrays only.

The published scalar inventory has one20000 at theta16, not two. The saved
primitive65 is therefore the entire isotypic component. The source simple
raising and lowering matrices are transposes in the sorted monomial basis.
The rational target vector Chevalley matrices are adjoints for the diagonal
contravariant form H_V with entries1 on v_i,v_-i and2 on z. Consequently
H_H^-1 iota^T intertwines every simple generator, where H_H is the induced
contravariant form on Sym²_0 V. This gives a Lorentz-equivariant projection,
not an arbitrary Euclidean projection onto a selected coordinate slice.

Normalize iota(v1²)=h0. Schur's lemma gives

  iota^T iota = N H_H,  pi_h = N^-1 H_H^-1 iota^T,

with N=h0^T h0. Thus pi_h iota=identity and the T0-coordinate row is exactly
h0^T/N on theta16, zero at every other source degree. The invariant-dual
construction is the same normalized intertwiner because this self-dual
irreducible occurs once; no extra65 projection or copy mixing is available.

Read h0,h5,h10 from the sealed SCPGRAV1 payload. Compute their squared
coefficient norms with two independent device reductions. Recompute the
previously certified h0 chirality norm histogram and require exact agreement.
For target tensors T0=v1², T5=2v1z, T10=2z²-4v5v_-5, the induced target
contravariant norms are1,4,24. Require source norm ratios1:4:24.
This does not regenerate their Lorentz lowering chains or huge matrices.

Use int64 with <=2,000,000 coordinates and coefficient magnitude<=1,000,000
per vector. Products and sums are then bounded by2*10^18. Fail closed on
bounds, mask degree/order, or ratio disagreement. Bind the historical source
and histogram receipts, tensor normalization proof and physical join.

The source Gaussian dilation U'=c^-16 T_c U preserves theta16 exactly.
A target physical vector-frame change transports tensor indices, not this
source normalization. The row must still be converted through the INVERSE
DUAL Clifford bridge before a multiplicity-space support test. Phi(h0) is
not being identified with that dual matrix. No sector test is part of this
gate. Run normal/memcheck/synccheck/replay under the shared GPU lock.
