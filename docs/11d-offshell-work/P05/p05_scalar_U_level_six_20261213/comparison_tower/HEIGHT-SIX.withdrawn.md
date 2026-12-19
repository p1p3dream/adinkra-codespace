# A height-six test without derivative grading

Continue the [free-deletion problem](BAND497.md). The first remaining
character, D=497, is excluded as well. Here is a general test using
the height of the multiplicity space, not its dimension.

## A bound on cycles that reach the first two layers

Write h for half the sum of the first two doubled weight coordinates
(permuting the axes in [NEUTRAL](NEUTRAL.md)). Let z be a smooth
pure charge at height one. Use the nilradical n of the two-plane
parabolic, with positive heights. It kills z. Suppose the complete
vertex module M has maximum height at most six. Then:

1. All Q_z cycles in M lie in JM.
2. If the map z:Y -> M1=JM/J²M is injective on the charge head
   Y=M/JM, cycles even lie in z M + J²M.
3. Under this injectivity, j1=dim M1 <= 9c + 64D, c=dim Y.

In fact H_z has nine creation-annihilation pairs by differentiating
the strict charge relations in a regular frame. Take as creators
the **constant** charges, seven of height -1 and two of height zero,
dual to the seven and two derivative partners of heights +1 and zero.
These signs are opposite the creator choice in NEUTRAL §2. The
quotient of H_z by these nine constant images has maximum height
at most -1: in the free exterior decomposition, using *all* seven
negative letters lowers a generating weight by seven, and H_z has
minimum height at least -6.

Cycle images in Y factor through this quotient, as boundaries and all
constant charge images vanish there. They are stable under n and the
height torus. But any nonzero such subspace contains an n-invariant,
and the n-invariants in a finite Spin(11) module are the top slices
of its irreducibles, always of nonnegative height. This proves (1).
Now cycle images in M1/zY also factor through that quotient, by (1).
The same argument proves (2): the invariant sequence embeds the
possible additional invariants of M1/zY in H¹(n,zY). Injectivity
identifies zY with Y shifted by +1 as an n and height module.
For 4224 and 1408 the unshifted H¹ heights are respectively 2 and 1.
Indeed in [Kostant's formula](https://ems.press/content/serial-article-files/28441#page=17)
the only length-one representative is the reflection in the omitted
simple root e2-e3. Subtract 1 plus its Dynkin label from height 3.
This can also be seen by starting the dual module at its bottom
Levi slice: after imposing the Levi relations the only remaining
simple-root relation is the power 1 plus that label of the crossed
raising operator, and duality reverses the relation height.

Finally restrict to the ten-space of TEN-SPACE as an ungraded module.
The g free generators and all line generators span M/WM. The latter
are cycles at the corresponding smooth lines, hence disappear modulo
WM+J²M. Thus M/(WM+J²M) has dimension at most g. Since the first-layer
image of W has dimension at most 10c, c+j1 <= g+10c. Now g<=64D.
No splitting compatible with the 32 charges is assumed.

## Injectivity for the 4224 case

When Y=4224 and the first layer contains 17160 and 37752, the two
projections of z tensor Y together are injective. They are forced up
to scalars by the spinor tensor rule. A kernel would be n-stable and
meet the top slice. There the map is tested on

    D8 tensor Harm³(D8) -> 222 + 422       (Spin(7) doubled weights),

where D8 is the eight-spinor and z is nonisotropic. The two targets
are the height-four slices of the indicated types, dimensions 35 and
189. At this maximum height the entire tensor is the product of
the top slices. Each target occurs once. Projection to 35 is contraction
against z, leaving as kernel harmonic cubes on z-perp. Those form an
irreducible 77 under the compact stabilizer, by the sphere argument
in TEN-SPACE.

The other projection detects that 77. Apply the vector bilinear
(s,v) -> ((gamma(a)s,v))_a to the first slot and a cubic index, retaining
the two remaining traceless indices. At s=z this bilinear is an
isomorphism on z-perp by the Clifford relations. Hence the resulting
map is injective on the 77. Its target 7 tensor 35 decomposes as
189 + 35 + 21. Neither smaller summand can receive an irreducible
77. The 189 projection therefore suffices, and by multiplicity one
is the required projection. [Weight fold](ten_six.rs), [control](ten_six.log).

## Application at 497

The inventory is [unique](ten_mid_check.log). The simple F has maximum
height four (four positive masks in either polarization) and X has
maximum two, from the [package list](ten_band.log). The height bound
follows since the height torus lies in Spin(10). Thus (1) holds.

There are two scalars, two copies each of 165,330,1408 and three
spinors. First f0 acts nontrivially on the scalars. Indeed use the
[singlet spectrum](ten_singlets.log) and the valuation rules of BAND497
with degrees 0012 | 4455. If the scalar constant block were zero,
the low four determinant would have order at least six. The only
principal four that could contribute at order two is the high block.
The fourth elementary coefficient has order at least four, so by
parity this block also has order at least four. Crossing terms cost
at least ten by [permutation enumeration](ten_497.rs) [log](ten_497.log).
This contradicts determinant order eight.

Choose scalar representatives a,b of depths l<k with f0 a=b. If
k-l>2 both leading dual forms are primitive. As in PAIR-GATE all
165 and 330 occurrences are exhausted at l-2 and k-2. Thus J² b=0
and the two-letter outputs on a lie at depth at least k-2.
Restriction to nine charges gives k>=8, so k is 11 or 13. Its
primitive triples include 1408, as do the triples for l (including
l=3). Thus both 1408 copies are at l-3 and k-3. Three-letter
outputs on a have depth at least k-1 and miss 1408.

Five-letter outputs on a are therefore zero. Otherwise a functional
on an irreducible component gives a nonzero alternating five-form.
Its trace is zero since J³ b=0. Every triple is then pure 3520:
the primitive triples have just two types, and 1408 is unavailable.
The three-slot Casimir mean would require

    163 = 165 + 6(c' - 275)/20,

impossible for an integral fourfold Casimir c'. Hence J^5 a=0.
Use the ten-space splitting: in free summands this puts a at exterior
depth at least six and in line summands at least five. The latter
generators already lie in JM by (1). Thus l>=6. There is no pair of
primitive depths from 3,5,11,13 satisfying l>=6 and k-l>2.

It follows k=l+2. The earlier primitive scalar has 165 and 330 in
depth l-2; their images under the dual f0 transfer require second
copies at depth k-2. More explicitly apply two letters to the two
dual scalar functionals: the earlier projection is the image of
the later one under f0*, so they are independent upon restriction
to J^(l-2) M. To see that the higher one attains k-2, evaluate the
leading k-form on k-2 letters followed by two. Its trace onto the
earlier scalar is nonzero; by permuting disjoint slots, the pair
projections of that trace also occur in the k-form. Thus J²b=0 as
before and k>=8. The earlier scalar must have depth 11 or 13.
By the triple transfer of RETURN330 both 1408s are away from the
head. Hence Y=4224, l=11, k=13.

The primitive scalar forces 17160 and 37752 in M1. Applying (2)-(3)
gives j1 <= 9·4224 + 64·497 = 69824. Neither 28314 nor 47190 fits
alongside the required 54912, and 462 is absent. The three-channel
determinant in RETURN330 now forbids the return to depth two, whereas
f0 a=b requires it by generation. This excludes 497 even in the
absence of a grading.
