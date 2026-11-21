# Rejection of a one-coordinate minimal trace shortcut

This is a negative diagnostic, not a trace construction. The exploratory v1
correctly returned passed=false. Version2 certifies the reason for rejecting
that proposed selector; it does not reinterpret the selector as successful.

Let J be the exterior mask65919, containing theta indices0,1,2,3,4,5,6,8,16.
Its weight is (7,7,3,3,3) in doubled orthogonal coordinates. Consider extracting

    [lambda24^2 lambda31^5 theta_J].

The lambda monomial has opposite weight. Because both first weight components
are -7, this coefficient is unaffected by the pure-spinor quadratic ideal:
no vector quadric can supply weights(-2,-2) simultaneously, while its degree5
multiplier has each weight component at least-5. All11 vector weights are
checked. Thus quotient ambiguity is not the cause of the failure.

In the eight-variable lowest first-two-weight slice put

    P = lambda24 lambda31 - lambda25 lambda30
        + lambda26 lambda29 - lambda27 lambda28.

P^2 lambda31^3 is a lowest vector of (02003). All five simple lowering actions
vanish, verified on the explicitly expanded16 ordered terms, with64 derivative
term checks and4 changed-coefficient detections. Its selected coefficient is1.
The corresponding degree6 lowest vector is P^2 lambda31^2 in (02002).

The unique exterior highest vector v in degree10, weight(6,6,2,2,2), has

    [theta_(J union {31})] v = 7

in the exact primitive normalization exported by the inventory. This is not
zero. In the invariant incoming singlet its coefficient at the lowest lambda
vector is a nonzero multiple of v. Applying k=lambda_a partial_theta_a gives
a nonzero selected coefficient from a=31 (minus7 in this normalization).
The only other possible preimage, a=24, would have theta weight(6,6,4,4,4),
which is above the (02002) highest weight and absent from that irreducible
source channel. Hence it cannot cancel this term.

Conclusion: this raw coordinate selector does NOT annihilate incoming exact
invariants. It must not be used as the cohomological trace. A highest-weight
representative and a dual cohomology functional are different objects.

Next gate: construct the needed dual linear combination across the three
singlets, verify that it kills the incoming image, and join its normalization
to the finite source comparison. No general trace, non-minimal measure,
source coupling normalization or irreducibility is established here.

The v2 diagnostic passes memcheck, synccheck, normal and replay. The v1
rejection is retained and bound alongside the validated diagnostic. No
publication-wide claim follows from this one-coordinate test.
