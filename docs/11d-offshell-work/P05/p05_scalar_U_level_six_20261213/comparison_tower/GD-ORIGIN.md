# G+D: four scalar symbol directions, but only two may extend

**G+D passes both the wave gate and the character test.** The proof
[GD-WAVE](GD-WAVE.md) uses the exact kernel in [GD-EXACT](GD-EXACT.md),
not just its modular upper bound. For this particular [mixed deletion](MIXED.md)
only freeness of its discarded image at the origin remains to decide.
That is a condition on all representations, not just scalars.

Work with the same ordinary comparison assumptions in characteristic
zero. Write F=(G,D) on the cubic cover A3, C=im F, L=ker F on the
cover, and M=ker(N -> C) after incoming gauge. Use the actual submodule
C, not the image of the specialized matrix F(0). Over the momentum
germ a free C is equivalent to L being a direct summand of A3 over
the base ring. No charge-linear splitting is assumed.

## Scalar test

There are 36 Spin(11) invariants in A3 at zero, 18 each in the
Cartan B3=4224 and ideal I3=1408 terms with exterior theta.
[Counts](gd_origin.log) use the [shifted Weyl numerator](gd_origin.rs).
No scalar is removed by incoming gauge there: the 55 term has
no such source, and the single Cartan source in B2 at theta 16
is already in im d1 by [SCALAR-JET](SCALAR-JET.md). In fact the
projection to B2 is onto on that scalar from d1 and there is no
ideal component there. The columns called Bbound and Ibound are
alternating counts, not ranks.

If C is free, M embeds on fibres and has exactly **two** origin
scalars by GD-EXACT, including the Tor correction once. Both must
lift to L, since A3 surjects onto N. Conversely every specialized
value of L belongs to M's image; there is no scalar gauge ambiguity.
Thus precisely two independent scalar values must lift. One must
be the theta-3 metric trace: MIXED puts the entire ordinary radical
in M's fibre, and the [ordinary origin content](CROSS-CUT.md) has
one trace among 231 bosons. Without freeness the wave result alone
does not imply this origin assertion.

## Literal symbol

On Spin(11) invariants use the commuting sl2 action on the exterior
space, with raising by the invariant symplectic two-form, lowering
by its inverse, and weight theta degree minus 16. Subtract consecutive
multiplicities on the ascending half of the [table](gd_origin.log).
In notation Vn for highest weight n (dimension n+1) this gives

    B3 : V11 + V5        I3 : V13 + V3
    B4 : V10 + V4        D target B3 : V11 + V5.

At zero G is one contraction, a lowest weight -1 operator, and
vanishes on I3. It has scalar rank 16 by SCALAR-JET (two Cartan
H3 scalars and no scalar boundary). Its two arrows are V11 -> V10
and V5 -> V4, each killing the lowest vector. D on I3 has two
contractions, hence commutes with lowering and has weight -2.
The sl2 tensor rule allows only V13 -> V11 and V3 -> V5.
Both arrows are nonzero by the rank-two test at theta 13 below.
In the binary-form model these lowest operators are, up to nonzero
constants, the second derivative in the high variable and multiplication
by the square of the low variable. Their ranks are 12 and 4.
The first kills just the two bottom vectors. On the two B3 vectors
left by G, D is zero: at theta 5 no target exists at 3, and V5
cannot reach V11 while the target V5 starts at 11, above 11-2.

Consequently the joint *specialized* scalar rank is **32**, not 34.
Its kernel has degrees 3 (I), 5 (B and I), 11 (B). If free, the
map from C/mC into the specialized target loses two scalar copies.
The extra lifted direction besides the trace must be **one line
at 5 or the line at 11**, not both. This separation is exact:
average finite jets over the compact group and extract a homogeneous
part with theta degree minus twice momentum order fixed. Each c
lowers this grading by one. Fixed-grade lifts are polynomials since
theta stops at 32. No arbitrary choice of an off-ray section is needed.

## Arithmetic and a first-order check

[Shared evaluator](gd_linear.rs) uses the cubic dual in symmetric
monomial coordinates. A transposed replacement has the negative
multiplicity of the new letter, including repeats. Starting at the
two extreme weights (33333,33111 in doubled notation), the simple
strings have 4224 and 1408 independent dimensions. Read G at the
pure fourth power (letter 31); for D use [the second anchor](row4224_1.tsv)
with each distinct removable quartic letter once and c(i)c(j), j first.
A nonzero output in these probes gives a lower bound. Determining
a highest system modulo 2147483647 gives liftable inputs because
its nullity equals the characteristic-zero multiplicity: unit pivots
then split the system over the local integers.

[Middle test](gd_middle.rs) at theta 13 on I uses the signed swaps
of equal-weight coordinates 01,23,34. These are determinant-one
lifts for simple roots pairing to zero, hence fix every lowest
vector. Incorporate the exterior reorder sign, discard inconsistent
orbits, impose all five lowerings and substitute on uncompressed
coordinates. [Log](gd_middle.log): 161432 positions, 14213 signed
orbits, 8038840 updates, two solutions with independent D images.
[Additional symbol checks](gd_corrected.rs) at 5,7,25,27,29,9,23,11,21
give [ranks](gd_corrected.log) 0,2,2,2,1,2,2,2,3 respectively.

At theta 5 both directions pass the **first-order** test. The vector
corrections in theta 7 have dimensions 2+3, with target dimensions
1+2 (G at 6 and D at 5) by [vector folding](gd_jetprice.rs),
[log](gd_jetprice.log). The correction map has rank 3, hence is
onto independently of the inhomogeneous derivative. Use **only**
the tagged correction ranks 2 then 3 in [the early log](gd_pre_tag.log).
The earlier untagged inputs were mistakenly assigned tag 1; its
derivatives, residues and augmented test are invalid. The fix in
low changes (i+1) to (i+v.is_some() as usize), identical for the
vector systems with Some(v). The [guarded driver](gd_degree5.rs)
now rejects mistagged inputs. The corrected separate derivative
reads have support counts (21,156) and (0,156); no numerical
derivative or normalization is needed for the surjectivity inference.

This is a necessary test only. In particular no equality between
rank F(0) and the minimal number of generators of C was used.
It changes neither the 256 wave result nor the ordinary 583 origin
cohomology or the separate matched defect 329273.
