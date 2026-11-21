# Scalar14 q and radical degree: frozen mixed-variance gate

September13,2026. Prerequisite for the equation-kernel/socle experiment,
not a physical quotient, equation, or completed image-lattice calculation.

Bind the scalar14 basis seal5b170281cdf30fd66e8de060d959756fe5a178025558e22b45e586238ffff93a
and physical/Fock join seal755fb426995529bc33fb01eb413f52a7660929f7b8c25968467078ccdc0e9014.
The latter has even parity, physical spinor basis norm1 and explicit G.

## Basis and variance

Contract the saved six projected trilinear arrays with the actual
independent physical embeddings. Each h and psi column has exactly two
nonzero redundant coordinates. Divide18 for each h leg and9 for each
psi leg, checking divisibility everywhere. This yields six independent
physical coefficient blocks, not14 expanded256-cubed arrays.

The ordered basis is hhh; hAA with h in positions0,1,2; AAA; hFF with h
in positions0,1,2; then AFF1,AFF3 with A in positions0,1,2. The two fermion
slots keep their left-to-right order. Bind ordinary real tensor component
formulas and the graded evaluation convention BBB+, BFF-. A change of
this basis sign is harmless only when every operator is conjugated with it.

These are covariant coefficient arrays C. The corresponding mixed tensor
is T=(G^-1 tensor G^-1 tensor1)C. Rather than confuse C with T, conjugate
the operator back to C coordinates after applying its mixed action.

## Exact physical operator formulas

First verify all1024 entries of the metric resolution

    sum_a c_a R2'_(alpha,16+a) R2'_(beta,31-a)
      =2 delta_(alpha,beta) on alpha,beta<16, zero otherwise.

Use the already certified physical charges Q0..15, whose squares are2.
Their stored matrices Q6=6Q have top block6BF and bottom block saved6FB.
Let Pi be the physical parity and barQ=G Q G^-1. Then

    q_C=-(1/4) sum_alpha barQ_alpha tensor barQ_alpha tensor1,
    N_C=8I+(1/4) sum_alpha1 tensor(Pi barQ_alpha)
                                   tensor(Pi Q_alpha)^T.

The last transpose comes from RIGHT matrix multiplication. No assertion
that Q is adjoint for G is made. Compute barQ by the explicit G2=2G and
I18=18G^-1 arrays, preserving denominator216 before content reduction.

## Compression and independent controls

Find14 independent evaluation coordinates on device: eight1x1 typed
blocks and three2x2 AFF blocks. Prove each pivot value/determinant nonzero.
Evaluate both operators at these coordinates and reconstruct the exact
rational14x14 matrices. Invariance and completeness of the saved14 basis,
and covariance of the joined physical operators, justify the compression.
Independent fixed coordinates test the reconstruction beyond its pivots;
they are controls, not a substitute for that completeness argument.

q leaves the third field type fixed and N the first field type fixed.
Their allowed scalar blocks have dimensions3,5,6. All other compressed
entries must vanish. Retain all exact pivot denominators and every failure.

With B=N-8 and C0=[q,B], verify in characteristic zero

    [q,C0]=B,       [B,C0]=-q.

The Casimir K=q²+B²-C0² must obey K(K-42I)=0 and tr K=546. In dimension14
these exact sl2 identities identify spin6 plus one trivial representation.
Thus q has eigenvalues-6,...,6 with a second zero, and N has degrees2,...,14
with a second8. This proves the finite degree control without a floating
or modular-only eigensolve. Use signed64 rational matrices with content
reduction and pre-product overflow guards; fail rather than overflow.

The precise q±6 eigenspaces, primitive A sign and actual image-lattice
line are subsequent gates. No ambient16m-vector construction is needed.

Additional exact controls: q² traces in its third-type h,A,psi blocks are
32,80,70, with block traces q equal zero. The same squared/block traces
hold for B=N-8 on its first-type blocks. The diagonal typed parity
P=(-1)^(parity(second)+parity(third)) has dimensions8 even and6 odd,
anticommutes with q and commutes with N (the producer checks the exact
entries). Together with the proved spin6 plus trivial sl2 module, this
identifies P with(-1)^N, including the extra degree8 line. This is the
parity used in the subsequent one-sign primitive contraction.

Reconstruction, independent-coordinate replay, scalar shifts and Casimir
trace products have their own pre-product signed64 guards. The raw-action
bound is not reused as a justification for later rational-matrix stages.
