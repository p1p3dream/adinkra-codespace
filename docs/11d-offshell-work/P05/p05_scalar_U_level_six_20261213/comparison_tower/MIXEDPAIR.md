# One common witness for 1408 and 10240

Work at homogeneous weight two as in [ORDER2](ORDER2.md). Every
nonzero combination of outputs supported on **1408, 10240 and
24960**, with arbitrary multiplicity subspaces, fails the free-image
condition at zero. In particular this is an exclusion for a product
of two projective lines, not a finite list of sampled slopes.

## Common solution

Take the [table](mixedpair.tsv) in the format of
[JOINT10240](JOINT10240.md): 1193 terms of degree 18 and 102 terms
of degree 20. Use them as v18 + t v20 on the parity ray. Unlike the
earlier construction, **all** cubic terms of grade nine were allowed,
not just multiples of the six marked ones. This matters for solving
the two pencils together. The table has weight (9,7,7,7,7).
The uncompressed [check](mixedpair.rs) uses the opposite ray
and descending theta order as in the earlier audit. Both 1408
anchors and both 10240 anchors kill this solution. The rows needed
have grades at least seven, since the total doubled sum is 37
and the exterior maximum is 30. Homogeneity separates all powers of t
as before, and losing all terms starting with cubic mask 3 breaks
every anchor test [log](mixedpair.log).

The pure intermediate 1144 of D3 also kills it. To see this without
assuming the cubic has zero projection to 1408, take the pure
10240 anchor 1, its 40 top dual rows, and fix the left letter at
each mask of popcount four. The remaining quartic rows have grade
11-3=8 and lie in the dual 1144 by the pure-anchor identification
in JOINT10240. They span 50 dimensions by integral elimination,
the entire top by [LAST1144](LAST1144.md). All 176 terms in their
evaluation cancel. Lower grades cannot contribute: the minimum is
seven, and quartic grades are even. This covers the extra 24960
output since its operator can be written through 1144.

## One derivative is enough

If the image is free, the leading term on this generic-rank ray lifts
to a kernel element over the momentum germ [criterion](TOP17160.md).
Choose any included 10240 row with coordinates x:y. At first order
apply functional 0 of [DUAL10240](DUAL10240.md) to the derivative
equation at theta degree 18. Its average kills all possible correction
terms for either anchor, independently of the ray solution. The new
table again has permutation sign, so the average on the derivative
equals the original read. In the original ascending frame it gives

    0 = (20640 + 2064) x + 0 y = 22704 x.

The [forward check](mixedjet.rs) tests the permutation generators,
varies each letter in turn, and pushes the resulting monomial up
the dual word in reverse order, with multiplicities. It uses the
skew-dual variation sign minus the parity of mask AND 21: the
shuffle exponent is the sum of occupied positions minus d(d-1)/2,
to which one adds d(d+1)/2. Omitting either variation changes the
value [log](mixedjet.log). The modular search read 22 on the first
useful normalized free column; clearing denominator 1032 gives the
same 22704. Only the integer verification is required.

Thus every included 10240 row would have to be pure 1144 (x=0).
If such a row or 24960 is present with any 1408, the *different*
[JOINT1408](JOINT1408.md) solution and pure derivative obstruction
apply. If neither is present, use [ROTATION1408](ROTATION1408.md),
[THREE1408](THREE1408.md) and JOINT1408 for the 1408 alone. If no
1408 is present either, the pure case is ORDER2. This covers all
nonempty subspaces in the stated family, not arbitrary extra outputs.

Build the two verifiers with Rust edition 2021, -O and overflow
checks on. No rank of a restricted search space is used to infer
an upper bound on the kernel.
