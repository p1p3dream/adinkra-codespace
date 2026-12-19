# Weyl source coefficient variance: failed join and impact boundary

The intended theta22 Weyl source join has failed its physical polarization
check. The numerical invariant projection is nonzero, but it must NOT be
promoted to a polynomial Lorentz-covariant metric-retention witness.
This note preserves all existing numerical payloads and bound proof files.

## 1. What failed

The declared input is p=v1, h=v2^2, with the explicit curvature tensor
(v1 wedge v2)^2. The quartic producer used C Gamma_[abc] as the coefficient
bivector and obtained eight nonzero active quartic coefficients. Its gamma,
antisymmetry, wedge replay, support, and primitive checks remain valid.
They did not check the actual formal PBW coefficient Lorentz action.

The subsequent complete scalar projection and its independent association
agree. The physical output, however, has the opposite imaginary off-diagonal
sign from the declared v2^2 polarization. It lies on the conjugate v2 line.
Changing the expected polarization after seeing that output is not a repair.

The owner's complete coefficient Lie preflight independently confirms the
issue: among107880 checked coordinates, the intended Cartan residual is
nonzero at eight entries, and the intended raising residual at sixteen.
The opposite Cartan and opposite-root diagnostics are zero. The first
reported Cartan cell has mask3271557120, actual -192i, expected +192i.
These are exact integer/Gaussian results, not a numerical near-zero issue.
A single failed intended Cartan identity already disproves the claimed join.
The opposite diagnostics do not establish a replacement global source map.

## 2. The actual coefficient convention

The sealed physical/Fock Lie join constructs a Clifford generator with

    K=(1/4) sum_(a,b) (L h^-1)_ab g_a g_b,
    {g_a,g_b}=2 h_ab,

where L is the spinor-label generator at its stated normalization. Its
commutator is

    [K,g_i]=sum_j L_ji g_j.

Consequently coefficient columns of an exterior PBW polynomial transform
by L. Coefficient bivectors transform by L T+T L^T. The producer's scaled
LC action is tied to the physical J2 by the existing all36 Lie joins;
for the declared highest polarization the required eigenvalue is +8i.

In contrast, the familiar identity

    C Gamma(gv)=g^-T [C Gamma(v)] g^-1

is a CONTRAGREDIENT coefficient transformation. It is correct as an
identity, but was matched to the wrong coefficient interface. In the
spinor-coefficient interface above the raised matrix instead obeys

    Gamma(gv) C^-1=g [Gamma(v) C^-1] g^T.

This explains the observed conjugate screen polarization. The earlier
claim that the name 'covariant D' alone justified inserting C Gamma3 into
the actual formal PBW coefficient array is withdrawn.

Merely substituting Gamma3 C^-1 changes the support from active quartic
to radical quartic. After L^3 this has N=7, not N=3. Under the already
bound image scaling, its scalar contribution is then divisible by s^2
relative to the primitive image generator. It is not a repair preserving
the previous unit witness. Restoring any literal-theta interpretation
requires the separate bridge below before a global conclusion is drawn.

## 3. Preserved results and claims now on hold

The following operator-module results do not use the disputed external
quartic source coefficient interpretation:

- the exact scalar14 invariant basis, q/N matrices, primitive amplitude,
  integral scalar image generator, and physical/Fock matrix joins;
- the intrinsic physical socle and its25 endpoint preimage identities;
- the actual-C selection rules on complete Morita types1,16,9 and the
  corresponding constrained physical inclusion;
- the exact nonzero inverse-Morita source element and its factored algebra.

The new quartic and overlap payloads remain useful exact calculations.
Their interpretation as the declared Lorentz metric source is false.

Separately hold the newer theta28 boost/locality no-go and the theta22
momentum-degree-two N3 identification wherever they rely on treating the
formal PBW labels as literal derivative labels without a duality matrix.
The inverse-Morita element itself remains valid; its numerical plain-
complement theta coordinate array is not, by itself, a certified Lorentz
join to the earlier ordinary-theta component convention.

The old unchanged transverse44 exclusion uses equal8+8 support, which is
unchanged by swapping the two halves. That observation makes it robust
against this particular swap, but is not permission to change its source
interface silently. Bind the bridge before transporting named fields.
No blanket relabeling of earlier producers is authorized by this note.

## 4. Smallest missing interface

The historical producer applies TWO maps: `repairpbw::duality` sends
masks to `~bitreverse(mask)` with charge-conjugation and derivative signs;
`theta_map` then applies bit reversal and the reference Clifford-metric
signs. Their composed mask operation is plain complement. Therefore the
first map alone is not a counterexample to the newer Phi=H_top alpha mask
rule. The unresolved issue is the complete signed, frame-dependent label
bridge and its Lorentz action. Equal masks alone do not certify that join.

The next prerequisite is only a32-label matrix interface, not an exterior
basis expansion. Determine and verify the actual constant label map A
between formal Clifford generators and ordinary-theta derivative labels:

1. Verify its Lorentz intertwining identity against the actual saved
   source-theta and coefficient-label generators, with their transposes.
2. Verify the momentum-dependent Clifford metric congruence for all11
   vector directions, not just the fixed null screen.
3. Verify the cyclic top-form map and the saved overall Q parity/sign.
4. Recover the resulting mask reversal and degree-dependent signs from
   this matrix, then transport boost weights and insertion degree.

A charge-dual matrix involving C and the reference Clifford metric is
suggested by the historical composition, but this note does not claim
that candidate satisfies all three joins.
Only after those checks may one state the all-degree metric stopping
rule or choose a corrected polynomial insertion.

This convention failure does not change the distinction between an
intrinsic on-shell physical image and an off-shell irreducibility theorem.
It does prevent the unverified polynomial metric source join from being
counted as completed work.
