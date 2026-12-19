# Full boxes for the paired two-form spectrum

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Two questions with different answers

Keep [DIRAC-WALL](DIRAC-WALL.md) A, in particular algebraic Spin
action, torsion-free fields, strong generic test over rational T,
a nonzero regular row and finite invisible K. Assume W=0.

* There is **no two-form-only exception to membership of the lift**
  in [CENTRAL-PHASE](CENTRAL-PHASE.md). Indeed the vector i_p Z
  in the ten-space is fixed by the stabilizer and hence zero by
  DIRAC-WALL B3. This works orbit by orbit, and the identity holds
  on L by reduced generic support and torsion-freeness. Now the
  transverse Z is in exterior-square of the ten-space, so both
  lifts of minus identity fix it, regardless of the base, connectedness
  or semisimplicity. In fact for the pure transverse two-form the
  closed orbit has semisimple Z (Jordan degeneration of the nilpotent
  part), so the stabilizer contains a maximal torus.
* The exception to **one geometric contribution** is real. Rational
  exchange in [PAIRED-ORBIT](PAIRED-ORBIT.md) respects the lift on
  both orbits. Here we prove that this particular generic character
  passes the **full** whole-box test with C=0, not just the endpoint
  differences and not just through a cutoff. Thus neither this
  character condition nor the lift alone excludes rational pairing.
  The displayed lattice there still fails visibility and has zero
  punctured null fibre. No alternative lattice with all the requested
  properties is certified by this calculation.

## B1. Positive endpoint transform

Use ordinary orthogonal weights throughout except in the reader.
Write G=B5, D=D5 for the compact spin groups; X is the whole D
character of the pair, not the Clifford multiplicity. Write F for
the 16-letter exterior character of [TWIST117](TWIST117.md), with
integral part F0 and half-integral part F1. Put S=product_i
(x_i^(1/2)+x_i^(-1/2)), the restricted 32. The D Weyl average of the
two fibre characters is F S/16: the two line twists supply the two
orbits of sixteen signed half-weights, and F is invariant under
all signed permutations. Pairing X with a D character thus takes
the constant term against this multiplier by torus reciprocity.
In particular X is flip invariant.

Define a candidate G multiplicity at type a by

    v_a = (1/2) <X, |Delta|^2 Res chi_a>
        = (1/32) CT [ F S |Delta|^2 Res chi_a ].

For integral a only F1 contributes. For half-integral a write
a=b+(1/2)^5; then chi_a=S chi^C_b with C the rank-five symplectic
character, and only F0 contributes. Using
|S Delta|^2=product_i(2-x_i^2-x_i^(-2)), the two formulas become

    integral a:    v_a = average on SU(2)^5 of (F1/S) chi_a,
    half a:        v_a = average on SU(2)^5 of F0 chi^C_b.

Here x_i are the doublet eigenvariables. The factor 32 cancels the
five rank-one Weyl divisors. This is a change of integration formula,
not an embedding of SU(2)^5 in Spin(11).

Both averages are nonnegative integers. For integral a the B
character is a nonnegative sum of C characters: multiply the B
alternant columns by x_i^(1/2)+x_i^(-1/2). Each row of ordinary
exponent a_j+5-j+1/2 splits into the two alternating rows at
a_j+6-j and a_j+5-j. The denominator leaves just the C denominator
(collisions or zero kill every other choice). In the numerator
the exponents remain in order, so surviving terms are precisely C
labels a minus zero-one vectors still dominant and nonnegative.
For half labels the numerator is already the C alternant, giving
the earlier S identity. C characters restrict honestly to the
block-diagonal SU(2)^5. Finally F0 and F1/S are themselves honest
SU(2)^5 characters by the finite reconstruction in C below.

## B2. Recover every box, including the kernel of Delta

Let V have the multiplicities v_a. For any fixed honest G type f,
consider the coefficient of the degree-n harmonic H_n in V times f.
This is well-defined before assuming admissibility of Res V since
f times H_n has finite support. Its generating series equals

    (1+t)/2 CT [ (F S/16) Res(f) det(1-h|E)/det(1-t h|E) ],

by the definition of v and the harmonic generating identity.
The formula is valid for real 0<t<1 by polynomial dimension growth.
For each eigenangle pair the ratio is

    (2-y_i)/((1-t)^2+t(2-y_i)),   y_i=x_i+x_i^(-1).

It is bounded by 1/t and tends to one almost everywhere on the
full torus. By dominated convergence the limit is <X,Res f>.
The coefficients on the left are nonnegative integers. Therefore
only finitely many are nonzero, and their sum equals that limit.

By B5 to D5 interlacing exactly the H_n contain a trivial D type,
once each. Thus the sum is also the trivial multiplicity on
restriction of V times f, allowing nonnegative summation in either
order. Every D type appears in some Res f, so Res V is admissible,
and <Res V-X,Res f>=0 for every f. These tests determine a
flip-invariant character: take the G label whose first four
coordinates are the D label's and whose last is its absolute last.
Restriction gives that flip orbit once per member plus strictly
smaller labels in the sum of absolute coordinates. Induct in each
parity. Both sides are flip invariant, so **Res V=X**.

This also proves polynomiality for all fixed tests for this pair.
It does not construct charge actions on V or a regular continuation
of X. In particular the unbounded denominator requirement relative
to any finite spectral core in [TRANSVERSE-TOWER](TRANSVERSE-TOWER.md)
remains, as does the normalized projector obstruction in PAIRED-ORBIT.

## C. Exact finite check

[ten_pairboxes.rs](ten_pairboxes.rs) enumerates all 65536 subsets
in doubled coordinates. To find candidate highest multiplicities it
applies the five rank-one differences to F0, and to F1 combines
division by S with the same differences, using
(1-x^(-2))/(x^(1/2)+x^(-1/2))=x^(-1/2)(1-x^(-1)).
It builds all weight strings back, including the S factor for F1,
and asserts equality of the entire two weight maps, not merely
their dimensions. [Log](ten_pairboxes.log): 282 and 92 distinct
ordered highest tuples, dimensions 32768 and 1024 before restoring
S, and 2873 and 2944 original weight keys. The trivial multiplicity
of the integral transform is 2, agreeing with TWIST117. The
all-label argument is B1-B2, not a finite extrapolation.
