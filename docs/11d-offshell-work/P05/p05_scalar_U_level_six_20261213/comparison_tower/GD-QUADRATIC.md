# G+D: both degree-five scalar directions extend to order two

Under [GD-ORIGIN](GD-ORIGIN.md), in characteristic zero, **every**
scalar solution with theta-5 leading term lifts through quadratic
momentum order (modulo the cube of the vertex ideal). The extension
is simultaneous for G and D. This does not address the theta-11
class, full lifts, or freeness. It makes an obstruction at degree
five impossible before the cubic momentum term.

Write F=(G,D), with coefficients F0,F1,F2 by momentum order. A
homogeneous scalar solution to this precision has components u0,u1,u2
at theta degrees 5,7,9 with respective polynomial degrees 0,1,2.
The linear equation is soluble by GD-ORIGIN. For *any* such choice,

    F0 u2 = - F1 u1 - F2 u0.

Both sides have quadratic momentum coefficients in B4 at theta 8
and B3 at theta 7. It suffices to prove F0 onto on these invariants,
without measuring any inhomogeneous coefficients.

## Trace plus harmonic

[Symmetric folding](gd_fold_check.rs) adds all unordered pairs of
vector weights (including zero and repetition) to the shifted highest
weights, Weyl folds, then tensors with exterior theta. This is a second
order of multiplication relative to [harmonic pricing](gd_harmonic.rs),
which decomposes the exterior product first. The incoming alternating
counts in the [price log](gd_harmonic.log) are not used as ranks.

| module at theta degree | Sym2 | trace | traceless |
|---|---:|---:|---:|
| B3 at 9 | 6 | 1 | 5 |
| I3 at 9 | 9 | 1 | 8 |
| B4 at 8 | 4 | 1 | 3 |
| B3 at 7 | 4 | 1 | 3 |

The trace map is the scalar theta-9 test in GD-ORIGIN, rank two.
On the traceless part, G vanishes on I3. The G block on B3 and
the D block on I3 each have rank **three**. Thus first solve G
on B3 and then correct D on I3. The entire quadratic map has rank
**eight**, not just the rank on the null quadric.

## Reproducible diagonal block certificates

[Price](gd_quad.log) and [solver](gd_steps.rs) use the vector dual
action, cubic cover and letter convention of [gd_linear](gd_linear.rs).
Work at 2147483647. Keep both symmetric tensor indices (one-based);
encode sorted i,j by i+16j. Order the 66 monomials by decreasing
weight paired with (5,4,3,2,1). Every simple lowering strictly
decreases this value. Thus the equations at a tag contain its
theta lowering and only already processed other tags. At each
step solve for the new tag and all coefficients of the prior
solution space together. A partial solution may disappear:
do not just append free vectors. This triangular construction
is bijective by induction. The per-tag sparse work limit stays
15000000. [B log](gd_steps_b.log) and [I log](gd_steps_i.log)
cover 202280 and 827896 positions, with largest updates 1071581
and 8984300 respectively. The final systems have dimensions 6 and
9, exactly the characteristic-zero counts. Hence the modular bases
lift over the local integers by unit elimination.

Read only the tag 170: both vector weights are (-2,0,0,0,0).
A trace cannot contribute there. Also the simple raisings used
to propagate the cubic dual probe cannot feed this lowest tag
from any other. Thus one may retain the tagged theta coefficient
and use the untagged action in the output calculation.

[Checker](gd_steps_check.rs) verifies all saved weights, independence
by a fixed coordinate subset, and the five lowering equations
in the ordered tensor square, with distinct terms split in halves.
Omitting the second tensor leg is detected on each bank. It shares
the cubic frame and vector conventions but evaluates the I output
by reversed contractions with a minus, using the exterior signs
directly. Reverse row elimination gives ordered pivot products
1288490169 on G and 86481729 on D, both nonzero; see [audit](gd_steps_check.log).
The products are rank witnesses, not canonical signed determinants.

Rust 2021 optimized, overflow checks enabled. Arguments: gd_steps
0 or 1 and a fresh bank path, checker with B and I bank paths in
that order. [Scratch hashes](gd-quadratic-banks.sha256) are relative
to the bank directory. No inference about strict irreducibility
from this finite-order test.
