# Three vertex loops and a first derivative

Under the hypotheses of [AXIS627](AXIS627.md), a nonzero free deletion
has D at least 641, i.e. at least 42,008,576 components. This is a
necessary bound only. Use [the sieve](ten_sieve.log) and [form counts](ten_627.log).
Here S denotes the 32, V the 11, A_s the charge at the origin and
B_s its derivative along unit p. Use the spin pairing J and f of
[SPIN12-GATE](SPIN12-GATE.md).

## One scalar, one vector, one S and one 320 (627 and 647)

The arrows from S to scalar and vector are both nonzero by
generation and [VECTOR615](VECTOR615.md); normalize them to J(s,a)
and beta(s,a), with (v,beta(s,a)) = J(s,gamma(v)a).
The scalar and vector are killed by A. For V the two possible
sources S and 320 already occur strictly earlier: the primitive
vector window uses both and each is unique.

Let L be the derivative of f. Its diagonal S block is lambda gamma(p)
by multiplicity one. On input p in V, the vector component of
A_s B_t p is J(s,gamma(p)t)p by the differentiated square and the
absence of alternating channels into V tensor Sym² V, as in
[PFAFFIAN606](PFAFFIAN606.md). Inverting the gamma trace gives
the S component of B_t p equal to t/11. Thus the scalar component
of A_s B_t p is J(s,t)/11. Contract with J inverse and divide by four:
the scalar component of L on V is -8(p,-)/11 since A_t p=0.

Differentiate [f,Q_s]=Q_{gamma(momentum)s}, from S to the scalar.
The terms [f0,B_s] vanish there by multiplicity one and nilpotence.
Only V can contribute to the scalar row of L. The equation is

    (-8/11 - lambda) J(s,gamma(p)a) = -J(s,gamma(p)a).

Thus lambda=3/11. This cannot match either generic character.
Applying the Pfaffian inversion of PFAFFIAN606 gives:

    D     six transverse traces                |11 lambda|
    627   -9   0  18  11   4   9                   25
    647   -2   6  16  11   7   9                    7

[Direct](ten_p627.log) and [opposite](ten_p627_alt.log) calculations
use different constructions. For the latter, X at 627 is two units
plus twice the vector plus three symmetric squares plus two symmetric
cubes of the 10. At 647 remove two units and a vector and add the
two half-spinors. These are precisely the [listed packages](ten_next_band.log).

## D=640

Use [the absent-spinor correction](NO-SPINOR640.md), not the
withdrawn fifth-harmonic test. The cases from 642 on are separate.

## Three loop equations (642)

There are two copies each of V,S,320,165,330 and no 1,55,462.
Project A_s A_t + A_t A_s from S to S. Only intermediate types
V,165,330 are possible. Each contributes a matrix on multiplicities
times the symmetrization of

    sum_{|I|=j} eps(I) gamma_I s J(t,gamma_I a),    j=1,3,4

respectively. Each matrix is the product of the two arrow matrices,
up to nonzero normalization. In the [five-bit convention](SPIN-JET517.md)
read output mask zero at s=0 (mask), t=0,7,15 and input a the
complement of t. The coefficient rows are

    -2 -10  20
     1  -9   6
    -1   3  18

of determinant 480 by [bit words](ten_loop642.log) and [wedge
operators](ten_loop642_alt.log). Thus each product vanishes separately.

S to V is invertible on multiplicities by VECTOR615, so V to S
vanishes. Also f0 kills S since the same three ordered products
vanish. It kills V by commutation and surjectivity. For V input,
the two-letter projection back to V is then zero: the only common
type of Lambda² S and V tensor V is the scalar, read by f0.
Since 320 to V is also invertible, V to 320 vanishes as well
(the intermediate 320 embeds into Hom(S,V)). Thus V is in the socle.

Both maps from 165 and 330 to S have full multiplicity rank.
Indeed every S functional comes by one letter from a V functional
on multiplicities. For any nonzero such V functional the primitive
leading depth is 11,13 or 15 by the vector window and exterior
freeness on nine charges. Its S projection has depth one less by
that same window. This S functional is killed by f0*, and its
predecessor mean is strictly between 96 and 112 by
[the S window](SPIN-JET517.md). V cannot feed S. Both remaining
types are compulsory. Hence both maps are invertible. The other
two zero products now forbid S to 165 and S to 330. The only
outgoing vertex arrow from S is to V; the only incoming ones
are from 165 and 330. The six-column contradiction of SPIN-JET517
applies on either diagonal multiplicity entry: 0=4.

## Remaining coverage

At 627 the other rows fail pair and four-slot counts. At 628 and
629 use pair counts or vector > spinor. At 636 to 638 use pair
or FIVE-SLOT. The first 640 fails the four-slot test. At 648
and 649 use pair, vector or isolated-axis tests. At 650 use
002 | 445. Only 445 can contribute at order two to the third
elementary coefficient, so its determinant costs four. The low
triple costs four and any crossing costs eight [as checked](ten_cut.log).
The [singlet packages](ten_singlets.log) have no zero eigenvalue
at any of these sizes. No claim at 651.
