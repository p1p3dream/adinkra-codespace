# Neither-pure H test: decide reciprocal scales on a given kernel

After imposing the [normal incidence and common TN-shift equations](p05_doublet_carrier_rank4_both_two_slice_join-20261202.md), let W be the scale projection of the homogeneous kernel. In linear coordinates on W write a=sL, b=tL, c=sR, d=tR. Feasibility over the complex numbers requires and suffices that some point satisfy ab=cd≠0. Multiplying one preimage, including its common shifts, by a square root of 1/(ab) restores both normalizations.

This has a small exact test, without solving a new polynomial system at each kernel:

1. Reject if any coordinate form is identically zero. Accept if q=ab−cd is identically zero and none of the coordinate forms vanishes identically.
2. Otherwise reject precisely when q is proportional to a², ab, or b². Test proportionality on the vectors of quadratic coefficients; keep the diagonal and cross terms.
3. In all other cases accept H-level containment. This says nothing about extending to transverse rows, a shared Hermitian metric, or a real witness.

Proof: infeasibility means V(q) is contained in V(ab). Over the algebraic closure this is equivalent to every irreducible factor of q dividing ab. Since q is homogeneous of degree two and a and b are nonzero linear forms, the only possibilities up to a scalar are the three forms above, including the case where a and b are proportional. This is a fixed-kernel decision. Applying it over a function field does not settle exceptional parameter values or prove a rational section.

The [checker](../../../scripts/offshell11/p05_six_reciprocal_scale_decision.py) accepts either a four-column scale basis or a homogeneous matrix with the scale columns last. Its fixed examples check the projection convention, repeated factors and a complex-only solution against direct reciprocal equations. No physical chart is decided by those examples.
