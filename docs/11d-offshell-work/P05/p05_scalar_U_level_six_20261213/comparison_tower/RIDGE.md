# A restriction on the two highest massive layers

Assume the characteristic-zero [strict free deletion](FREE-DELETION.md)
hypotheses. Use doubled weights. Let n be the largest first coordinate
in the generic Spin(10) multiplicity representation. Write a for the
largest second coordinate there at n, and b for the corresponding
maximum at n-1. That layer exists by [TOP-FOUR](TOP-FOUR.md).
Put m=n+8. Then

    m >= 12 and a > m-14  =>  b >= a+1.

The same conclusion holds for m=11, a=3. In particular a=n is
impossible for n>=3. This test does not require a bound on support.

## Why both sides must use the upper channels

On the origin fibre the top W0 at m is a transverse Spin(9)
representation with largest first coordinate a, and the next
layer is S tensor W0 plus Delta. Restriction to Spin(8) gives the
tails of the n and n-1 packages for W0 and Delta respectively.
Interlacing is triangular with leading tail equal to the highest
weight (with last sign paired). Thus Delta has no constituents
with first coordinate above b, even as a virtual character.
Write G_j for exterior j of the transverse nine-vector, V_i for
gamma-traceless spinor i-forms. S=V0.

Use K for the kernel of lowering X from the top and D for the
kernel of transposed raising. At each channel in S tensor W0 the
multiplicity space P is a sum of the multiplicity spaces of the
feeding species, by the spin minuscule rule. With u copies available
in W1, dim K + dim D >= 2 dim P - u. The mixed first derivative
pairs K at one channel orthogonally to D at another, in both
directions, by the transverse gamma block. On shared species
the edge is a nonzero scalar times the multiplicity pairing for
each adjacent pair (difference 2 in one coordinate); the loop
has this property when the last coordinate is positive. See
[ADJACENT-BLOCKS](ADJACENT-BLOCKS.md) and [PF-LOOP](PF-LOOP.md).
In particular at even m every first channel has a loop, so Delta
is effective there: any negative coefficient contradicts the
kernel sum, also u >= 0 where P is empty.

Take T lexicographically largest in W0. On every pure T line the
forward action must use a channel of first coordinate a+1. Indeed
use X(q) of [EIGHT-SUPPORT](EIGHT-SUPPORT.md) on a vector of
coordinate -a. The seven-derivative test forbids a kernel because

    a+7 > (m-3)-7+3.

Dually, on a highest vector of coordinate a, missing these same
channels kills every transverse label of first coordinate +1.
At the origin the letters anticommute, so move any such letter
to act first. Only eight labels of coordinate -1 remain. The
top has injective word pullback from head height 3, length
k=m-3, by [SEVEN-LEVI](SEVEN-LEVI.md) (the proof there replaces
14,11 by m,k). Thus k>8 is impossible, and in the exceptional
k=8 case the final coordinate 3-8=-5 is outside the head.

## Propagation with mixed feeders

Suppose b<a+1. Every channel in question has u=dim P.
Start at T+(1,1,1,1), fed only by T by lexicographic maximality.
Its loop makes K and D exact annihilators. Some nonzero pure
T vector on one side is therefore in the kernel. Propagate that
same vector to all shifts with first sign positive. With last
coordinate positive this follows from the incoming edge and the
child loop: on T their scalars are nonzero, and on the child
Ann D equals the loop applied to K. The dual argument is identical.
These shifts are connected to the all-plus shift: turn minus
signs to plus from left to right, preserving dominance.

For a trailing zero first restore every trailing zero to 2,
then lower them from right to left. At each such step, the
child feeders P form a subset of the parent feeders Q: at the
changed coordinate every child feeder has 1, which also reaches
2. Suppose Ann D_Q = L K_Q for an invertible scalar per species
L. Both edge orthogonalities give

    dim K_P <= dim(K_Q intersect P),
    dim D_P <= dim P - dim(proj_P K_Q).

Indeed the edge maps K_P into L K_Q supported on P, and D_P
annihilates the projected K_Q after diagonal rescaling. The sum
is at most dim P, hence equality everywhere by the kernel sum.
Intersection equals projection, and the child kernels are the
restricted parent kernels up to invertible species scalars.
In particular they again satisfy the asserted annihilator identity.
All diagonal changes preserve P and commute with the species
projection. The pure T vector propagates also down these steps.
This contradicts the two required hits. No splitting of arbitrary
mixed kernels was assumed.

## Low top heights

At n<=2 there are at most seven package IDs (0 through 6),
excluded by [EIGHT-SUPPORT](EIGHT-SUPPORT.md). At n=3 the only
remaining top is pure S. Use the F equations on the image of the
transpose of the forward channel map, as in [SEVEN-HEADLINES](SEVEN-HEADLINES.md).
At k=8, F3 has zero kernel on both heads
([single test](ten_eleven_spin.log)). With grade 3 absent,
[THREE-KERNELS](../compensator/THREE-KERNELS.md) requires every
line to use all of 1,2,4: grade 0 requires 3 and two grades never
suffice. Each transpose is therefore onto, so F1,F2,F4 must hold
on the same functional. In [the mask test](ten_eleven_sall.log)
mask 22 is absent from the lists of positive nullities for dir 0
on both heads. This excludes n=3. The pure spinor case at n=5
is already excluded by SEVEN-HEADLINES.

At n=4 a<=2, hence W0 consists of forms G0 through G4. G4 must
occur. Otherwise the joint F equations [here](ten_lower_form.log)
give F3 full column rank 4302 and F2 rank 6249 on all feeders
(G3; G2 plus G3). Thus each G3 line uses only V0,V1. Take the
blade (4,1,6) in the split basis. Its Clifford multiplication
and the multiplication after any one interior contraction kill
q, so V0,V1 vanish there. This violates the seven-derivative test
at coordinate -2. After dropping G3, F1 on G1 plus G2 has rank
2478/2478 ([log](ten_twelve_low.log)); V0 alone fails on (4)
and (4,1) in exactly the same way. At n=6 if a<=2 and only
G0,G1 occur, F1 has rank 219/219 (first test of
[the log](ten_g1_fourteen.log)), and the same (4) test applies.
[Reverse-order control](ten_small_recheck.log) gives full ranks
for all four tests. In both cases a top of scalars alone is
impossible: F0 requires the exterior mask to contain all eight
positive first-bit letters, so its first coordinate is 16-k,
greater than 3 at k=9 or 11. The wedge condition holds for
each positive letter separately; insertion cannot cancel.
