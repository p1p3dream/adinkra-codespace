# A spectral test on one axis and a late-return test

Under the hypotheses of [BAND440](BAND440.md), a nonzero free
deletion from the strict ordinary incoming module N satisfies

    rank_T C >= 497 · 65536 = 32,571,392.

No homogeneity of the quotient is assumed. The lower bound is not
claimed sharp. It does not imply strict off-shell irreducibility
modulo gauge.

## Inputs

The [opposite half-spin check](ten_mid_check.rs) extends the independent
enumeration with all price tests through 497. Its [rows](ten_mid_check.log)
agree with the [streaming screen](ten_band.log). Columns in the D rows
are 1,V,320,S,1408,4224,28314,462,47190. The next line gives degrees of
all symmetric traceless B5 constituents repeated with multiplicity, then
165 and 330 counts. [PAIR-GATE](PAIR-GATE.md) removes 451,461, the first
472,483 and 496: each has more scalars than 165s. The remaining data
before 497 are as follows. Letters in a string are individual degrees,
not doubled weights.

    D     axis singlets by harmonic degree    positive eigenvalues
    440   0347                                6 8
    450   001446                              6 6 8
    472   0112345667                          8 8 8 8 8
    485   0245                                6 7
    486   012445                              6 7 8
    492   01134667                            7 8 8 8
    495   000444                              6 6 6

The axis is a non-null momentum direction v, normalized to square one.
The singlets are Spin(10) invariants; by branching each harmonic gives
one. Use the operator B(t)=f(tv) of [SPIN12-GATE](SPIN12-GATE.md) on
this space. The generic spectrum of B(t)/t, including negatives of the
displayed values, follows from the centered Clifford number operator
whether or not f0 vanishes. [Direct exterior check](ten_singlets.rs)
pairs exterior powers with the multiplicity packages
[log](ten_singlets.log). An independent fold by number followed by
branching gives the [same singlet inventories](ten_windows.log).
In each listed case the determinant of B(t) must have order exactly
the matrix size.

## Axis obstructions

An entry between degrees i,j has order at least |i-j| and parity
i-j. Indeed it comes from an equivariant polynomial in momentum
between harmonic tensors: invariant contractions pair indices, traces
vanish, and the volume tensor cannot contribute with only three
symmetric groups of indices. At equal degree the constant block is
nilpotent. Put it in strictly upper triangular form by a constant
multiplicity change. Thus on and below its diagonal the order is at
least two. These are lower bounds, not assumed exact valuations.

* 440 and 485 have distinct degrees, so B(0)=0 on the singlets.
  The degree zero position has no degree one neighbor, so its row
  in the first derivative vanishes, impossible.
* 450: split 001 | 446. In the third elementary coefficient only
  the first triple can contribute at order two. It must vanish there
  since each eigenvalue has order one. Each triple determinant now
  has order at least four by parity. Cross terms of the full
  determinant cost at least ten, so order six is impossible.
* 486: split 012 | 445. The same argument uses the last triple;
  cross terms cost at least eight.
* 492: split 011 | 34 | 667. Write a,b for the outer triple
  determinants' order-two coefficients. The third elementary
  coefficient forces a+b=0. The sixth at order four is ab (the
  outer six positions, with no cross term at this order), hence
  ab=0. Both triples then have order at least four. The middle
  pair costs two and cross terms in the full determinant cost at
  least ten. This contradicts order eight.

[Exhaustive permutation check](ten_val.rs) bounds every principal
triple, every relevant six and every crossing term [log](ten_val.log).
The estimates can also be read directly: a cheap triple needs a
constant upper edge of a repeated degree and a return through its
immediate neighbor. For 492 a cheap six needs both constant edges
and four one-step edges.
* 495: B(t)^2=36t² I identically, by the generic spectrum and
  diagonalizability. Its first derivative B'(0) is zero by the
  gaps. On the three-dimensional scalar block the first two even
  coefficients N and R obey N²=0 and NR+RN=36 I. The latter makes
  every N-cycle an N-boundary, impossible in odd dimension.

## The other 472

Here one scalar uses the sole spinor, and needs the sole 1408 away
from the head. Thus Y=4224 and its scalar has depth eleven. The
first-layer cap 8·4224+128·472=94208 does not fit 47190 in addition
to the forced 17160+37752. There is no 462 or 28314 even in M.
Therefore the three-channel premise of [CARTAN-ANGLE](CARTAN-ANGLE.md)
holds. By the [two-letter test](RETURN330.md) and the compulsory
nonzero f0, the actual return to the other 4224 must use 47190.

Apply the same opposite-line calculation to target 47190 = 44442.
The test function of r masks now has bit counts
((r+1)/2 four times, (r-1)/2 once), and still only masks of size
at most three. For r=1,3,5 there are 0,6,54 columns and no survivors
of the simple-root equations. The last simple root uses the
lowering that kills the lowest covector, hence its transpose on
coefficients. Thus the 47190 is in J^7 M. Applying another charge
shows that the second 4224 is in J^8 M. Consequently f0 raises
depth by at least eight on all of M.

All leading alternating forms are therefore primitive: tracing two
letters factors through f0 and lands strictly deeper. Their lengths
are at most sixteen by symplectic exterior algebra. Test the second
4224 at each possible even depth. Use CARTAN-ANGLE with equal bit
counts r/2; the target lowest vector is now for 33333 instead of
44444. The lowering argument and polynomial on the source are
unchanged.

    r             8     10    12    14    16
    columns    1970   3529  3460  1785   427
    after Levi    3      4     6     5     1
    after angle   0      0     0     0     0

[Short target](ten_47190.rs), [log](ten_47190.log);
[late target](ten_late_ranks.rs), [pivot lists](ten_late_ranks.log).
The [control](ten_late_control.rs) generates new columns and
uses opposite simple roots where allowed, reverse pivots, and
direct expansions on the indicated tails instead of propagating
the equations. [Full ranks modulo 65521](ten_late_control.log)
confirm the exclusions independently of the original modulus.
This contradicts the second 4224 and completes the stated bound.
