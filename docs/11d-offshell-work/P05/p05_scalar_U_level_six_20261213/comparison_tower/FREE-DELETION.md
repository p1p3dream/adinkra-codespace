# What the strict quotient tests decide

Work at the momentum origin in characteristic zero, with Spin(11)
covariance (complexify for the representation tests). T is the local
momentum ring or its completion. N denotes the ordinary incoming
module before imposing the field equations. The problem here is an
even surjection N -> C commuting with all 32 charges, with C nonzero
and T-free. It is **C that would be removed**. The wave condition
for the dual reduction is a further requirement, not an assumption
needed for the size bounds. See [MIXED](MIXED.md) for the actual
signed pairing, gauge assumptions and the separate wave test.

There are two complementary results.

* [Homogeneous symbols](WEIGHT-TWO.md): no nonzero simultaneous
  weight-one and weight-two output system in that theorem has free
  image. The proof includes continuous families and intersections,
  not just single rows. [Weight three](WEIGHT-THREE.md) has an
  inventory and [a partial test](W3-CARTAN.md), not an exhaustion.
* [All derivative orders](TRANSFER661.md): even without a grading on
  the quotient, a free deletion needs at least 661 generic Clifford
  simples, or 43,319,296 components. This is a **lower** bound.
  A character that passes the tests is not a construction.

## Reading order for the second result

1. [TEN-SPACE](TEN-SPACE.md) and [TEN-GATE](TEN-GATE.md): the
   auxiliary exterior algebra is the algebra of charges at zero
   momentum. Use the ungraded splitting on the actual module, not
   a differentiation on the associated graded. [TEN-RANK](TEN-RANK.md)
   explains the generic Clifford factor and character inversion.
   [TEN-TRACE](TEN-TRACE.md) is a separate graded refinement.
2. [TEN-CASIMIR](TEN-CASIMIR.md) and [PAIR-GATE](PAIR-GATE.md):
   slots of primitive alternating tensors constrain predecessor
   types. **PAIR-GATE supersedes the first-scalar step** in TEN-GATE
   and RETURN330. Depth three must be included.
3. [SPIN12-GATE](SPIN12-GATE.md): the invariant two-charge word
   cannot vanish identically. [RETURN330](RETURN330.md) supplies
   the three-channel determinant. [BAND440](BAND440.md) and
   [BAND497](BAND497.md) combine branching, late returns and
   one-axis spectral conditions.
4. [DESCENT509](DESCENT509.md): the four-slot requirement, including
   the ungraded gap case. The [height argument](HEIGHT-SIX.md) is
   withdrawn and is **not** an input.
5. [SPIN-JET517](SPIN-JET517.md): an explicit differentiated
   bracket contradiction. [FIVE-SLOT](FIVE-SLOT.md): the integral
   five-slot coefficient and multiplicity test.
6. [ONE-SCALAR](ONE-SCALAR.md) and [PFAFFIAN606](PFAFFIAN606.md):
   the degree-13 contraction and an independent generic trace test.
7. [VECTOR615](VECTOR615.md) and [AXIS627](AXIS627.md): the universal
   vector bound, scalar socles and the rank-two spectral filter.
8. [LOOPS651](LOOPS651.md): three vertex loop equations and the
   scalar projection of the differentiated charge commutator.
9. [RETURN661](RETURN661.md): the extra scalar column and a trace
   test on repeated types. See [the correction](NO-SPINOR640.md).
10. [TRANSFER661](TRANSFER661.md): separate replacements at 641 and
    653 by the gamma trace and the rank-one loop argument.

The separate 256 nonzero-null wave states, ordinary origin cohomology
dimension 583 and 329273 standalone matched-image defect do not
count deletions. No change is made to the ordinary +2 versus raw -4
normalizations. These tests do not prove a global action, establish
strict closure by homotopy, or decide general off-shell irreducibility.

## Beyond the finite bound

[Two-package theorem](TWO-PACKAGES.md) excludes, at all multiplicities,
the transverse family of arbitrary singlets and vector times full
spinor. Its local inequality applies more broadly. The trace in
RETURN661 also excludes every positive multiple of the restricted
three-form: both the numerator 52 and required 44 scale linearly
from four copies. This is a character exclusion, not an exclusion
of every multiplet containing a three-form.

[Receipt partition](ten_partition.log) assigns the 81 remaining
inventories from D=510 through 660 to the tests above. The
[checker](ten_partition.rs) matches the 78 common entries and
tests all three endpoints. It checks assignment and counts, not
the mathematical proofs. No withdrawn estimate is used.
