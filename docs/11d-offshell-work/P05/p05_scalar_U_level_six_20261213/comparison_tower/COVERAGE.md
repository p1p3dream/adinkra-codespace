# What the two-letter tests decide

Use [the parent and contract](REDUCTION.md) and [the complete
homogeneous symbol inventory](ORDER2.md). The question here is
whether the image of a nonzero strict covariant map to unconstrained
theta targets can be free at zero momentum. An image excluded here
cannot be the free discarded quotient of [MIXED](MIXED.md).
This does not classify nonfree gauge quotients, higher-order maps,
or strict off-shell irreducibility.

## A common direction for many simultaneous outputs

Define the following three lists by their action at total grade 18
of [TOP17160](TOP17160.md). In a double type x:y always means
the precise anchored coordinates of [double.log](double.log).

1. **Invisible**: every subspace on 1408 and 10240, and the unique
   rows 3520 and 24960. The first three have maximum coefficient
   grade below six. For 24960 use the pure 1144 description;
   the intermediate itself vanishes in this grade.
2. **Detected**: the single types 5280, 28512, 45056, 91520,
   160160, 137280, and the lines 0:1 of 4224 and 0:1 of 36960.
3. **Other**: larger subspaces or other lines of the last two
   pencils, and 274560 or 302016.

Any list of outputs drawn from the first two groups with **at least
one detected output** fails, independently of the number of copies
or slopes on invisible rows. To see this, take the first pure binary
cube and the ten filled positive letters together with one second
theta letter at each of the six orthonormal sites. This section
annihilates the entire 17160 intermediate by the formula for A in
ORDER2. All six single types in group 2 have nonzero representatives
through that intermediate (including 137280, by the positive-letter
test and its multiplicity one). On the 4224 line the exact diagonal
from [RESONANCE](RESONANCE.md) becomes 30(6-2j-n); this section has
j=0 and n=6. For 36960 it is exactly the end cube killed by the second
anchor in [TOP36960](TOP36960.md). Thus **all** included outputs
kill the very same section.

If the joint image were free the constant term would have to lift
on the rotated ray, still in grade 18 since the transverse momenta
are grade zero. On any single detected row this is impossible.
For the six single types this is ORDER2: the mixed binary coefficient
f1 must be killed by the three a derivatives, which are nonzero on
the rotated reduction. For this 4224 line f1 has n=4, i.e. Fock occupation two, so
the very same three annihilators suffice. For 36960 only the two
end cubes survive in the rotated basis. A mixed coefficient cannot
be nonzero there. This uses the common first-ray solution and one
second-ray contradiction, not an implication from a single-image
theorem to a stacked-image theorem.
The two occupation conventions are complementary. Explicitly the
first cube is 31 cubed; use theta mask fee8e880 in increasing order.
For a in {3,5,6,9,10,12} the section contains theta at b=31-a, so
c_a kills it, but p_a=c_a c_b/h_a is **one**, not zero. The occupation
used for a Fock annihilator c_a is c_b c_a/h_a=1-p_a. Therefore the
Fock count is 6-n. [Direct control](bridge18.rs) raises the original
monomial and applies the two letters on unscaled theta. It reads the
two anchors at one identifying output word per type:
(-4320,0)t for 4224 and (-1320,0)t for 36960 [log](bridge18.log).
In particular 1:8 of 4224 does NOT kill this particular witness.
The full vanishing for 0:1 uses the previously established diagonal
and end-column tests, not inference from those two individual words.

Separately, any of the eleven singular 4224 lines **alone** with
arbitrary invisible rows still fails by its own RESONANCE witness.
This does not combine different 4224 lines in the same map.


## When only invisible rows are present

* Without 3520, [MIXEDPAIR](MIXEDPAIR.md) excludes **all**
  subspaces. It uses a common 1295-term witness and the derivative
  read 22704 x. The pure case uses the separate
  [joint 1408](JOINT1408.md) and
  [isolated 1408](THREE1408.md) certificates. For a stronger
  two-functional test of 10240 by itself see [DUAL10240](DUAL10240.md).
* With 3520, its isolated case is [GRADE16](GRADE16.md).
  If every additional output factors through 1144 use
  [PURE3520](PURE3520.md), a different 849-term witness.
* The remaining invisible case needs 3520 **and** at least one
  nonpure row of 1408 or 10240. Vanishing on the first slice does
  not establish a free image.

## Outside those lists of exclusions

[ROTATION4224](ROTATION4224.md) excludes every isolated 4224 line.
[TWO-FLIPS](TWO-FLIPS.md) and [SCALAR-JET](SCALAR-JET.md) cover the
two Cartan-only single types. General mixtures involving group 3
are not classified by these arguments. A generic injectivity result
on a weight slice is not a verdict at the origin.

The 256 nonzero-null waves, 583 ordinary origin comparison and
329273 matched-image defect remain distinct. The ordinary +2 and
raw -4 conventions have not changed. No physical calculation enters
these new algebraic tests.

To check receipt identity without repeating computations, run
`sh check-coverage.sh` in this directory.
