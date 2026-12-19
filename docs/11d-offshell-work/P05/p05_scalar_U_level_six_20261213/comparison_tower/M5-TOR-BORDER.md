# Three toral rows and the L34 derived-root alternative

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract and rows

Direct visibility (K=0), strong test over rational T, as in
[M5-PAIR-TOP](M5-PAIR-TOP.md). Here and below "connected" refers
to the SO image. L39, L60 and L34 still have toral possibilities.
We remove the **entire A1 alternative on L34**, and bound the
connected toral cases at arbitrary bracket rank. This is not an
exclusion of L34 itself. L39 is connected by M5-L39. Do not apply
a connected torus constant term to additional components on L60
or L34 unless their integrated contributions vanish.

## B1. L34 with a root

By the same normalizer and index argument as M5-PAIR-TOP B1 the
A1 alternative is connected (aut2, ix1, reflection already used).
Use coroot and centre coordinates

    (1,0), (0,1), (-1,-1), (-1,1), (-1,0).

The pair test there with b=1 works with a modification. Keep all
distinct ambient planes, even the repeated horizontal one. For
independent pairs, the maximal absolute slopes are (1,2),(2,1)
and the others lie below (1,1). They come from (1,0),(-1,1)
and (1,-1),(0,1), respectively, with the same positive sign
for the repeated choice. These unimodular cones contain the
first quadrant. All five plane values are nonzero. The same
six leading minus signs give a strictly positive top coefficient.
Horizontal parallel terms cost less: for a numerator weight (m,0),
equal signs give at most (1+|m|) times t^|m| and opposite signs
give t^|m|/(1-t^2); no other weight enters. At infinity their
growth is at most degree max |m|, strictly below the (2,1)
bound (at least twice max |m| by reflection symmetry). Thus
they cannot cancel the top term. This is an identity of rational
functions; no assumption about positivity of the virtual test.

Use B3 of M5-PAIR-TOP without a seven condition. Double only
the centre for the reader; all spin labels now have odd centre
and there is **no neutral letter**. A positive-centre polarization
uses an arbitrary subset of the displayed SU(2) strings. The
centre twist is integral in the doubled convention since the
total descends on c-even vectors. Try both exterior parities;
the shifted centre there must be even. [Reader](ten_m5a34.rs)
and [log](ten_m5a34.log): 378 distinct nonempty characters,
39,074 trials, all fail the trivial-test lower or upper
inequality by degree 7. This uses no assumption on bracket rank.

## B2. Uniform twist reduction for the connected tori

In plane coordinates the ordinary weights are

    39: (1,0),(0,1),(-1,-1),(-1,1),(-1,-3)
    60: (1,0),(0,1),(1,1),(-1,1),(-1,-1)
    34: as in B1.

We show that the c-even trace U **contains weight zero**, even
for degenerate brackets. Use the radial argument of
[M5-L39-TWIST](M5-L39-TWIST.md) B2 with its D_i. Group the
repeated pair as one event of probability D'=2D-D^2. If U had
zero constant coefficient the entire trivial series would vanish.
The single terms in the radial expansion are first-order; the
rest are at most second-order by the pair integrals (D'<=2D).
The first-order limits against U of D or D' are nonnegative and
each dominates half the sum of the coefficients along the
corresponding line of integer multiples, by D'>=D. Existence
for D' follows by squeezing onto the wall, or convolution:
D has coefficients e/(1+t) times t^|j| with e=1-t, and
D^2 at j has coefficient

    (e/(1+t))^2 t^|j| (|j|+1+2t^2/(1-t^2)).

Thus each first-order term vanishes, so no weights on any
of those lines occur. Every single integral then vanishes
identically, including the grouped one.

Let R be the product of the complements minus one plus the sum
of grouped probabilities. It is the expected excess count over
one, floored at zero. For any fixed distinguished event, R
dominates the sum of its pair products with the others (count
the excess when it occurs), and is at most the sum over all
pairs. After division by e^2 any subsequential weak limit is a
positive measure on the pair intersections. An ungrouped pair
contributes mass 1/(4|det|) per intersection by the Fourier
calculation in M5-L39-TWIST. For an upper bound double that
when an event is grouped; for a lower bound keep it unchanged.

* L39: the second plane makes determinant one with every other
  plane, giving at least 1 at identity. Off identity only the
  pairs of absolute determinant 2,2,3,4 can contribute, at
  most (1/2+1/2+2/3+3/4)/4 in total.
* L60 and L34: there are four distinct directions. A coordinate
  direction pairs unimodularly with all three others, giving
  at least 3/4 at identity. Only the diagonal pair has determinant
  two, giving at most 1/4 away from identity.

The identity mass strictly dominates. Since |U|<=U(1) and
U(1)>0 the real integral cannot vanish, a contradiction.

## C. Finite connected-torus prefix

[Reader](ten_m5torprefix.rs), [log](ten_m5torprefix.log).
All exponents here are doubled. Use the even-minus sixteen signs
as representatives of opposite pairs, and choose any number per
nonzero restricted weight up to its multiplicity. This covers
all active opposite pairs: if both signs were represented choose
among the two lists to reach the required total. Swapping a
polarization costs an overall monomial and possibly swaps parity.
For k selected pairs and no active weight-zero letters take
even/odd (choice 0) or odd/even (choice 1) subsets for c-even
and c-odd. With at least one active zero letter take both subsets
on both sides (choice 2), ignoring a common multiplicity.
The possible added rank then runs from 1 to twice the number
of zero pairs. This follows from the same Clifford block argument
as M5-PAIR-TOP on the Lie cover; radical letters act by zero.
A torus twist translates both characters by -y for a listed
c-even weight y by B2.

For each trial require nonnegative harmonic coefficients and the
Abel upper bound through degree 26, on c-even with test 1 and
on c-odd with the restricted spinor test (the lifts cancel).
A trailing value next to y is unused Abel budget on the second
test, not a proof of termination. The rank bins count normalized
trials, not geometric orbits. At full rank the remaining doubled
y are:

* L39: 11, as in M5-L39-TWIST.
* L60: 0, +/-(2,0), +/-(0,2), +/-(2,-2).
* L34: choice 0 has (+/-2,+/-2); choice 1 has
  (+/-2,+/-3),(0,+/-1),(0,+/-3), independent signs.

In particular on connected toral L34 only ranks
12,16,18,20,24,28,32 survive the prefix. Rank 12 cannot
carry the ordinary wave: every bracket minor of size 13
vanishes generically and hence on sections by torsion-freeness;
on the ordinary wave the restricted bracket has rank 16.
The same argument removes all ranks below 16 in the other
bins. These remain necessary conditions. They neither solve
the whole-box inequalities nor construct a null fibre.

## D. Extra fixed tests on the prefix survivors

On the connected torus of L34 one must also have

    Re U(pi,b) = 0   identically in angle b.

Indeed use M5-LOCAL B1 at t=-(1-epsilon) with a smooth cutoff
on a generic profile of the line a=pi in the two angles a,b.
In cosines this profile is -1 twice, cos b once and -cos b
twice. Away from cos b=0,+1,-1 the only preimages are a=pi,
b up to sign: the repeated a cosine must be -1 or -cos b;
in the latter case two of the three remaining angles b',b'+a,
b'-a would have to be pi, forcing a=0 or pi. The two
preimages are inverses. The determinant numerator is strictly
positive nearby. For a-pi=s the repeated denominator is
comparable to (epsilon^2+s^2)^2, with all other factors bounded
away from zero. The common 1+t gives only epsilon. If the real
part is nonzero choose the cutoff nonnegative, supported where
that sign persists on all lifts, and positive on a short arc.
Already |s|<epsilon gives growth at least constant times
epsilon^(-2), impossible. Continuity gives the identity everywhere.

[Second reader](ten_m5torcols.rs) joins just the saved survivors.
For L34 it forms the cosine coefficients by folding over signs
after shifting by -y and multiplying by the horizontal sign.
On all three connected tori it also requires nonnegative prefixes
and the Abel bound for the five honest tests exterior^j of the
eleven-vector, j=1..5, through degree 32. [Output](ten_m5torcols.log)
prints the rank bins and the maximal nonzero-label masks, not
every surviving twist at lower rank. On connected L34 this
eliminates rank 18 and choice 0 at rank 32. At full rank 8 signed
possibilities remain. At ranks 16,20,24,28 respectively the
normalized counts are 80,256,210,56. On L39 the rank-17 count
drops from 278 to 254; on connected L60 rank 19 drops from
685 to 681. Full-rank counts 11 and 7 do not drop. These are
not successes on the all-character test.
