# A canonical upper construction for the necessary mixed equation

September 13, 2026. Analytic comparison, not a full auxiliary completion.

Let psi_a be a full vector-spinor potential with ordinary gauge variation
p_a epsilon, not the gamma-traceless Lorentz320. Put

C_ab=p_a psi_b-p_b psi_a.

Introduce the bosonic tensor space

X_can=S_charge^* tensor (V^* tensor S_psi), dimension11264.

An element has components X_(gamma,a)^delta. Define two local maps:

```
(l_alpha X)_a^delta=X_(alpha,a)^delta,
(v_beta psi)_(gamma,a)^delta
  =sum_b (C_charge Gamma^b)_(gamma,beta) C_ba^delta.
```

Here C_charge is the pinned invariant charge pairing. It must not be
confused with the vector-spinor curl C_ab. The first map is invariant
charge evaluation. The second uses the symmetric vector charge bilinear
and the gauge-invariant curl. Both are Lorentz covariant. l is constant
and v has one derivative, with no momentum inverse.

The symmetry of C_charge Gamma^b gives directly

```
(l_alpha v_beta+l_beta v_alpha)(psi)_a
 =2 B_alpha,beta(p) psi_a
  -2 p_a sum_b(C_charge Gamma^b)_(alpha,beta) psi_b.
```

The second term is an explicit ordinary gravitino gauge variation.
Thus S(l,v)=2B I on the full gravitino gauge quotient for all momenta
where that quotient is interpreted, without imposing Euler equations.
This is an ambient polynomial identity modulo the displayed gauge map,
not a timelike fitted identity or division by p0.

The Lorentz decomposition of X_can is the existing one used in the
26-parameter Euler-factor classification:

1 + 2*(11+55+165+330+462) +65+429+1430+3003+4290.

It supplies an analytic upper construction for the necessary equation.
It is not a claim that all these components are necessary. Nor does it
identify these tensor parameters with components of ordinary scalar U.

This factor can guide a smaller channel test: the frozen793 seed omits
one four-form injection, both five-form injections, and the hook sectors.
Test the omitted form injections first before expanding every hook map.
The conclusion from the793 curl20 calculation concerns its fixed span;
it does not contradict the canonical larger construction.

The rest of the block algebra remains essential. l/v alone do not close
the bosonic anticommutators, the enlarged copy/Z construction still has
B0<-Z and other residuals, and a finite off-shell auxiliary formulation
requires all mixed blocks plus algebraic elimination to the physical
Euler/gauge theory. This note establishes none of those further claims.
