# Printed metric theta-five diagnostic

Read the two metric terms in the theta-five expansion of the ghost-number
three vertex in [Ben-Shahar and Guillen](https://arxiv.org/pdf/2305.19898).
This experiment tests a stated interpretation, rather than silently declaring
the full source phase convention settled.

Use the typed gamma dictionary, theta_source=lambda_source=(1+i) B times
the physical spinors, epsilon=-h/2, and unchanged formal momentum. For the
specific ordinary-matrix bilinear operations in that dictionary, the leading
metric term is 6i times Phi_h^(0). Dividing the printed metric theta-five
terms by this same 6i predicts

    U_h^(1) = (G1-G2)/24,

    G1 = sum eta_r eta_c v^r v^d w^(rc)
                     (theta C Gamma^(c e p) theta) h_(de) p_p,
    G2 = sum eta_a eta_b v^a v^b v^d
                     (theta C Gamma^(a b e p) theta) h_(de) p_p.

The a,b sum is over all ordered indices; implementation uses a<b with a
factor two. Gamma words are fully antisymmetric, so repeated indices give
zero. Increasing theta-pair coefficients have their factor two. The metric
coordinate has two symmetric placements except on its diagonal.

Evaluate these shapes independently at the bound pure-spinor point on the
726 selected metric/momentum coefficient rows. Test

    k(G1-G2) = 24 t Phi_h^(0).

Also export a three-column row-space diagnostic for kG1,kG2,tPhi_h^(0).
Do not fit a different coefficient and call it the printed formula. A run
can complete successfully as a diagnostic while this candidate identity
fails; the comparison boolean and residual count are separate outputs.

A positive result tests this convention interpretation at a bounded point.
It is not a global polynomial gauge comparison or a full source-phase join.
A negative result identifies a failed interpretation or implementation to
investigate, not a contradiction of the paper. No irreducibility claim follows.
