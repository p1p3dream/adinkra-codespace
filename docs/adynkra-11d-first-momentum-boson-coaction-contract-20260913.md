# First-momentum boson-input supersymmetry coaction

Use the established equation

 partial_parameter Phi_B1+s_parameter(p)Phi_B0-Phi_psi0 FB_parameter(p)
   +t(p)J_B0 = k J_B1 mod I.

The new leading boson homotopy provides one J_B0, not a unique one. Allow
its two inequivalent closed-gauge adjustments, corresponding to Hom from
S tensor (Sym2 V plus Exterior3 V) into the spinor gauge parameter. Their
t images enter the first-momentum equation and can affect the gravitino
cohomology class. k-exact adjustments can be absorbed into J_B1. Do not
call a failure for a fixed arbitrary J_B0 a physical obstruction.

The comparison input W=S_parameter tensor V_momentum tensor
(Sym2 V plus Exterior3 V) has dimension 81312. At internal degree seven,
target is Gamma_3 Exterior^4 S, gauge Gamma_2 Exterior^5 S, preceding
S Exterior^6 S and Exterior^7 S. The target homology is the full vector-
spinor gravitino representation; count every Hom(W,V tensor S) channel.
There is no gauge-position homology at this internal degree, unlike the
preceding leading boson homotopy calculation. Thus the predicted image is
gauge_quotient-previous+initial, and closed target is image+target_homology.

Start with exact character counts before choosing the smallest sufficient
coefficient experiment. GPU source-weight caching avoids repeated tensor
unranking in large histograms. All exterior counts have an independent
GPU dynamic-programming check. Signed-sum bounds are below 7e16, inside
i64, and individual histograms have total dimension below 487 million.
This inventory is not a coaction or irreducibility proof.
