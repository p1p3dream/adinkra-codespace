# Complete physical gravitino frame at the second null momentum

Transport the bound 128-state gravitino basis at p=(1,1,0,...) to
q=(0,0,1,i,...) with the explicit complex Lorentz transformation N.
Its nontrivial columns are N(e0)=i e3, N(e3)=i e0, N(e1)=e2,
N(e2)=-e1. The other seven coordinate axes are unchanged.

Use spin lift S=(1+i Gamma0 Gamma3)(1-Gamma1 Gamma2)/2, with the
inverse factors in reverse order and opposite signs. The producer checks
all 11,264 spin-lift coordinates, all 1,024 charge-pairing coordinates,
and all 45,056 inverse-transport coordinates. It also verifies slash,
gamma-trace, divergence and complementary gauge conditions on the complete
transported physical basis. Invertible transport preserves its 128
independent classes.

All checks pass in memcheck, synccheck, ordinary execution and replay.
The common-denominator-two transported representatives have maximum
integer component 1. Omitting the gamma-trace contribution changes 64
checks. Payload SHA256:
4077902cbda0d83cbc0c6d10b0c3870c6fed0e622d920324e58cfcabcb459b93.
Normal execution is 0.239 seconds and replay is 0.189 seconds.

This is input preparation for the three-fermion cubic Ward identity.
It is not itself that identity or an irreducibility certificate.
