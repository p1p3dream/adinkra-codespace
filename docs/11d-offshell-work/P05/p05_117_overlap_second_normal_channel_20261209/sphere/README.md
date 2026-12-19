# Exact quadratic and quartic compact sphere rule

Use the nine signed SQPGATE1 axes with Gram squares q=(1,−2,+2,−2,+2,−2,+2,−2,+2) in the chosen alternating order, and radius squared R²=−2 in this slash convention. The formulas are for the polynomial in the **unscaled transverse vector**; non-spherical probe directions are allowed as evaluations of that polynomial, not as new physical momenta or unqualified normalized spin transitions. In particular, keep the common normal variable and isolate any normalization scalars using the coefficient formula before evaluating e_i±e_j. Do not silently replace the radius-dependent s² by its new value at each probe.

For homogeneous P₂, P₄ and constant c, define A_i=P₂(e_i), B_i=P₄(e_i), and let C_ij denote the coefficient of t_i²t_j² for i<j in P₄(Σ t_i e_i). The desired mean is
$$
 c-\frac2{9}\sum_i\frac{A_i}{q_i}
 +\frac4{99}\left(3\sum_i\frac{B_i}{q_i^2}
                    +\sum_{i<j}\frac{C_{ij}}{q_iq_j}\right).
$$
This is the metric Wick identity in dimension nine. Mixed t_i³t_j and t_it_j³ cancel by averaging the two signs:
$$
 C_{ij}=\tfrac12\{P_4(e_i+e_j)+P_4(e_i-e_j)\}-B_i-B_j .
$$
Mixed monomials involving three or four distinct axes have zero moment and do not need sampling.

## A compact rational rule without homogeneous inputs

For a polynomial f of degree ≤4 in the actual axis coordinates, first replace it by its globally even part e(v)=(f(v)+f(−v))/2 unless parity is already proved. Set c=e(0), a=e(e_i), b=e(2e_i). Then
$$
 B_i=(b-4a+3c)/12,\qquad A_i=(16a-b-15c)/12.
$$
For i<j take (C_{ij}=[e(e_i+e_j)+e(e_i-e_j)]/2-c-A_i-B_i-A_j-B_j). This uses 91 rational directions for an already-even polynomial: one origin, 18 axis radii, and 72 signed pair directions. None require square roots. It works when q_i+q_j vanishes because the probes are formal polynomial evaluations. Homogeneous quartic alone needs 81 directions, homogeneous quadratic only the nine axes. If unknown odd parts must be removed, use the additional sign reversals in the definition of e.

## Trace/harmonic shortcuts and limits

Equivalently use the isotropic inverse metric Laplacian Δ_g, with the mean
$$
 c+(R^2/18)\Delta_gP_2+(R^4/792)\Delta_g^2P_4.
$$
In original raw transverse variables, Δ_g=∂₀²+4Σ_{i=2}⁵ ∂_i∂_{i+5}. If a native symbolic contraction can emit these first and second metric traces, pair-axis samples are unnecessary. Harmonic degrees 2 and 4 and the radius-times-degree-2 harmonic drop out; this is useful only if their removal can be proved before value transport. In particular `Delta_g^2` retains actual pair contractions and does not in general reduce to a sum of diagonal axis quartic values.

If the **unaveraged scalar integrand itself** is already Spin(9)-invariant in the same common frame, then each homogeneous component is radial: P₂ is proportional to g(v,v), P₄ to g(v,v)². A single nonisotropic axis and its two radii suffice in that special case. Ordinary left trace cancels left conjugation, but generally leaves a multiplicity vector and a raw noninvariant detector. Scalar invariance of the averaged output, or the disappearance of a trace-free left operator, does not establish that the raw detector integrand is radial. Exact Ward relations can simplify only after identifying their scalar action on the complete input, output, and normal frame; no such shortcut is assumed here.

The integer Rust check tests all 715 monomials of total degree ≤4, including the odd controls; arithmetic is scaled by 99 to avoid floating point. The exact log records no seed, bracket, or grade-four diagnostic read. Rebuild with rustc --edition=2021 -O check.rs -o check and ./check.
