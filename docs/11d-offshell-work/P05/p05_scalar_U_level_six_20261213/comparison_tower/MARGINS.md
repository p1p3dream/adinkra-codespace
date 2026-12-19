# Which change could matter?

Use the grading and total complex of [NEUTRAL](NEUTRAL.md). These
are implications for the strict gauge problem, not additional spectra.

## Without a kinetic form

Suppose only that the ordinary 583 is a charge-stable subspace W.
Then the charge homology of the auxiliary quotient A cannot be
self-dual even as a graded stabilizer character. In fact if heights
of absolute value at least four are reciprocal, the excess of invariant
multiplicity at -3 over +3 must be

    -2 + 4b + e  in  {-2,-1,2,3}.

This follows by keeping the two sides of the final equation in NEUTRAL
separate. This is a test of an actual candidate without assuming an
action. It is **not** a prohibition on non-self-dual strict modules.

## Perturb the ordinary assumptions

Keep support [-3,1] for the shifted positive Tor and [-2,2] for W.
Suppose Rpos[-3]=m+L. The cancellable target at -3 must be b(2+L):
a subcharacter s+tL divisible by 2+L has s=2t by evaluating at
the negative central element of SU(2). There is only one L.
With a neutral Ward pairing the next **effective** representation must be

    B[-2] + H(W)[-2] - I[-2] = m + L + b(2+L)(U-2).

Thus exactly m-4b invariant slots must be used, between zero and
the number available in Rpos[-2] and W[-2]. For ordinary data m=2,
capacity one. Consequences for changes to actual minimal relations:

* Extra scalar or vector Tor_1, in any number, do not change these
  two counts. A single extra two-form Tor_1 gives m=3, still impossible.
  Adding scalar or vector fields to the radical does not help either.
* One further spinor Tor_1, or a scalar in Tor_2, makes the invariant
  count two. Both invariant slots are necessary, with b=0. A two-form
  added to W also adds one possible invariant, which has to survive
  charge homology and not lie in I. A second extra two-form in Tor_1
  instead reaches m=4, with b=1 necessary.
* Algebraic gauge redundancies that cancel by unit pivots change none
  of these tests. A new parameter name alone is not a change to Tor.

[Enumeration](margins.log) tests these necessary counts only. It does
not show that such an altered tower exists, preserves the ordinary
origin cohomology, or has the correct waves.

## Independent outgoing module instead of a self-pairing

Take two strict presentations M,N with the original Tor and W types;
here N is arbitrary, not the fixed ambient reference. If their auxiliary
quotients have a perfect cross Ward pairing at zero, their charge
homologies are dual. In the same proof use the polynomial

    C(M)* - C(N) = f (u^(-7) P(M)* - P(N)).

The two extreme coefficients of the parenthesis are b_N at -4
and -b_M at -3, by applying the height-four argument in both orders.
No self-duality is presumed on either side. At -3 the invariant equation
is now -2 b_M = -2 + 2 b_N + e_N, and conversely for M. Hence

    b_M + b_N = 1,     e_M = e_N = 0.

In fact B[-2]+H(W)[-2]-I[-2] must be zero on the b=0 side and
(2+L)U on the b=1 side. This gives a concrete direction test on a
proposed **independent** equation presentation. It neither constructs
such a partner nor identifies equations with fields automatically.
