# The first q2 spinor cannot repair the missing gravitino trace

The unique gauge-inert two-momentum spinor contraction considered here
has the polynomial form

```
T_2(p,psi) = p^2 Gamma^a psi_a - Gamma(p)(p^a psi_a).
```

It vanishes on `psi_a=p_a epsilon`. On a transverse gamma-trace input
`psi_i=Gamma_i epsilon`, it equals `10 p^2 epsilon`, so at nonnull
momentum it is a nonzero spinor source direction. Composing it with the
saved theta21 `00001` embedding gives the exact `L10 wedge epsilon`
highest source, up to a nonzero normalization. It has the correct
combined source grade `theta21 - 2 q2 = 17`.

The standalone theta21 source has nonzero ambient `Fhat120` image on
360 cells, but it does not lie in the constrained source. At `p=z`, its
`M_+`, `M_-`, and `N_old` residuals have respectively 2, 2, and 58,368
nonzero cells. Their first values are
`(-11,891,880, -11,891,880, -2,080)`. The q1 alternating theta19
spinor source on the same trace-highest input has first values
`(19,819,800, 19,819,800, 135,200)` at the identical matrix cells.
The exact `M_+/N_old` minor of these two directions is
`1,566,556,992,000`, so no nonzero linear combination of these two
source directions can land in `C_+`. The `M_-/N_old` minor is the same.
Arbitrary nonzero Clebsch rescaling of either column cannot change
this nonspan conclusion.

The q2 result is byte-identical in normal, replay, memcheck, and
synccheck modes, with zero sanitizer errors. Its receipt is
`psi-q2-theta21-spinor-membership-v1/seal.json`, SHA-256
`03d3dcc8db44a506aad11fea7bb5245c4b235421d8f9157e714ed1a70b46579b`.

This excludes only repair by the specified q1 alternating spinor and
q2 gauge-inert spinor directions. Other q2 channels, especially the
two theta21 `30001` highest copies, and higher derivative order remain
open. The result says nothing about generic-null physical128 retention
or full off-shell supersymmetry.
