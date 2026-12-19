# Finite obstruction for the complete q,p^2 scalar algebra

Status: the exact descendant report contains all seventeen roots. All four
GPU modes passed and were retrieved. The implication below therefore applies.

## Class and the universal relation

Let q be the fixed invariant quadratic spinor-derivative operator and let
s=p^2. Consider only polynomial scalar operators P(q,s) on one ordinary
scalar superfield. No other invariant tensors, parent fields, compensators
or gauge quotients are included.

The bound Fock description at a non-null momentum gives the q eigenvalues
(k-8)*sqrt(s), for k=0,...,16. Therefore

    R(q,s)=q product_(m=1..8) (q^2-m^2 s)

is the zero operator on the generic momentum fiber. Its coefficients as an
operator on the finite exterior superfield are polynomial in momentum, so
vanishing on the dense non-null locus proves the global operator identity
R(q,p^2)=0. This is an analytic consequence of the previously bound Fock
normalization, not a new expansion of an order-34 differential operator.

## Why leading-data corrections cannot evade the primitive test

On the ray p=t e used in the previous primitive-graviton gate, write

    q=(Lambda-t Z+t^2 L)/2.

Let Pi be the fixed projection onto the primitive middle-degree space P16,
a sum of trivial Lefschetz strings. It commutes with q and Z, and both
Lambda and L vanish there. Thus

    Pi q=-(t/2) Z Pi.

Every Lorentz descendant of the certified graviton highest vector remains
in P16, since the symplectic contraction is Lorentz invariant. Suppose a
chosen such vector h is the undressed leading datum of a formal solution
U_h(t), with U_h(0)=h and P(q,t^2) U_h(t)=0. Project onto the Z eigenspace
with eigenvalue z. If h has a nonzero component there, then

    P(-t z/2,t^2) [Pi_z U_h(t)]=0

forces P(-t z/2,t^2)=0 as a scalar polynomial in t. At least one coordinate
of the bracket has nonzero constant term, so it is a unit formal power
series and cannot annihilate a nonzero scalar polynomial.

This is why corrections at other theta degrees or positive momentum
orders cannot repair a missing scalar root in this particular class.

## Finite support criterion

The proposed GPU calculation starts with the already bound highest h and
applies f1,f2,f3,f4,f5 twice. The original vector and the endpoints after
five and ten steps all belong to the same 65-dimensional Lorentz irrep.
Every lowering coefficient is checked by independent scatter and gather.
The report must show that their combined Z support is

    -16,-14,...,14,16.

If it does, a constraint admitting independent formal continuations for
all these graviton data must have P(t r,t^2)=0 for every r=-8,...,8.
Divide P(q,s) by the monic R(q,s) in Q[s][q], leaving a remainder H of
q-degree at most 16. Over Q(t), the polynomial H(q,t^2) then has seventeen
distinct roots, so H(q,t^2)=0. The substitution Q[s]->Q[t], s->t^2 is
injective, so H=0. Consequently P is a multiple of R and is itself the
zero operator.

Thus a full-support report would exclude every nonzero operator in this
entire scalar polynomial subalgebra under the stated undressed-leading-data
criterion, not just all operators below an arbitrarily chosen order.

## Boundaries

This does not classify all Lorentz-invariant scalar differential operators.
It does not exclude constrained gauge subquotients, multiple parents,
compensators, or embeddings whose graviton first appears with momentum
factors. It does not prove irreducibility or absence of off-shell supergravity.
The criterion U_h(0)=h is essential and is not silently weakened or enlarged.

## Recorded finite witness

The original highest vector has Z support 0,+/-4,+/-8,+/-12.
The five-step descendant supplies +/-2,+/-6,+/-10,+/-14.
The ten-step descendant additionally supplies +/-16, with one nonzero
coefficient at each extreme. Together these exhaust all seventeen values.
All6,229,916 independently gathered lowering coefficients agree. The
largest coefficient magnitude is73920, far below the proven integer bound.
All four modes have payload SHA256
fe4f50543115ff9ff8ae10903c6411c06cf5bb7a6aa44141b4969b4bcc9ac6d9.
Thus the finite support hypothesis in this proof is verified, not assumed.
