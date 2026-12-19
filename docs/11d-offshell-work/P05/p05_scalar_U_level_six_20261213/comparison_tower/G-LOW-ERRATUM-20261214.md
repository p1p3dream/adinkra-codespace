# G-LOW erratum: the Cartan cubic, 14 December 2026

For [STRICT-DECISION](STRICT-DECISION.md), outcome irreducible holds only for the saturated criterion over rational T, and the same note shows the selected module cannot be ordinary supergravity through zero while every ordinary-vertex model is saturated-reducible.

## A. Contract and correction

[G-LOW.md:26-28](G-LOW.md#base-and-finite-tests) describes the Cartan
**cube** incorrectly. Read the character there as

    B₃ = Sym³ S - (Λ² V) ⊗ S,     5984 - 55 × 32 = 4224.
    B₂ = Sym² S - V - Λ² V,        528 - 11 - 55 = 462.

S and V are the 32-spinor and eleven-vector before restriction to Spin(10).
The second line was already correct. Subtracting all 66 × 32 products
in degree three as if independent gives 3872, short by 352. The first
line is an identity of characters, **not** a claim that the 55 quadratic
generators suffice as an ideal or that their ordinary cubic images have
rank 1760 modulo the vector relations.

## B. Upstream trace

* The ordinary [vertex receipt](../../p05_117_transverse_restriction_20261212/regular/strict_parent/vertex.log)
  records ranks 11 and 352 for the vector relations and their linear
  products. Thus Γ₃ = Sym³ S - V ⊗ S has dimension 5632.
  Under the [ring premise](PLANE.md) the highest products x³ and xb
  give the two summands 33333 and 33111, dimensions 4224 and 1408
  ([head](SPIN12-GATE.md)). The former survives on the Cartan orbit
  and the latter is in its ideal. Thus the further quotient removes
  precisely 1408. By the minuscule rule Λ² V ⊗ S has doubled highest
  weights 33111, 31111, 11111 once each; the last two make up V ⊗ S.
  This gives the net character above, including the 352 correction.
* [g_char.rs](g_char.rs):124-148 constructs the symmetric cube, then
  pairs distinct indices from eleven vector weights, subtracting 55
  copies of the spinor with the corresponding weight shifts. The
  assertion is 4224. Lines 149-164 restore both kinds of quadrics
  when subtracting the square. The Euler dimension is
  4224 - 462 + 32 - 1 = 3793. The separate generic Cartan cohomology
  premise gives the subtraction of two trivial multiplicities
  ([SCALAR-JET](SCALAR-JET.md), section 1).
* Hence ker G has character (1408 - 55) F + 2, with the parentheses
  denoting the difference of the restricted representations. Its
  dimension is (5146 - 3793) × 65536 + 2 = 88670210. Lines 165-180
  emit [g_char.txt](g_char.txt): five doubled D5 coordinates, k, 0,
  n, r, where k is ker G, n the raw cubic multiplicity, r the G
  image multiplicity and k+r the ordinary multiplicity after gauge.

## C. Checks on existing receipts and downstream reach

**Matched data.** I checked the table arithmetically, without regenerating
characters, solving matrices or running any physical test.

1. The 126 distinct stored weights have k positive, n >= k+r, and
   nonnegative last coordinate. Restoring a second sign only when
   nonzero gives 197 signed weights. Weighting k by the D5 Weyl
   dimension product with doubled rho (8,6,4,2,0) sums to 88670210.
   The maximum first-four sum is 20, and [one_flip.log](one_flip.log)
   gives 12 for F, matching the 32 cap in [CARTAN-THREE](CARTAN-THREE.md).
2. The five first-coordinate bins in G-LOW contain 12,15,14,28,57
   rows. [g_bank.rs](g_bank.rs):558-566 reads a path argument, not a
   hardcoded table. All 126 weight and (n,r,k) records match both
   the begin records of [g_bank.log](g_bank.log) and the bounds
   headers of [g_rank.log](g_rank.log). This does not verify the five
   gb-*.data payloads, absent here at the names in g_bank.data.sha256.
3. For every one of the 78 exact rows of [gd_kernel.log](gd_kernel.log)
   the raw count matches n, joint rank plus X equals k+r and X matches
   [mix_support.txt](mix_support.txt) column 7. The extra weight
   (11,3,1,1,1) has n=k=1, r=0, consistent with [last63.log](last63.log):39.
   These are comparison checks in [GD-EXACT](GD-EXACT.md), not a new
   derivation of joint ranks from G alone.
4. Interlacing both sign-restored tables with 4000, 2220 and 3111
   gives (145,256,394) for ker G and (89,91,170) for X. Thus the
   [GD-WAVE](GD-WAVE.md) upper bound remains 795 - 350 = 445 under
   those inputs. Its separate lower certificate is addressed in
   [GD-TRANSPOSE-REVIEW](GD-TRANSPOSE-REVIEW.md), not tested here.
   Summing the two multiplicity tables on the 27 signed F entries
   of one_flip.log, including repeats, gives 665 and 197. Their
   difference 468 matches [gd_six_generic.log](gd_six_generic.log)
   and [GD-SIXTH](GD-SIXTH.md), independently of the 445 calculation.

**Static source trace.** I found these 27 Rust files in this tree with
literal g_char.txt references. Names omit .rs; bin/ means
slopes36960/src/bin/. The list distinguishes the quantities read,
not the correctness of every later use.

| Use | Readers |
|---|---|
| Raw and ordinary counts, base rank joins or gauge subtraction | g_check, g_audit, jlow_support, jguard, j5280_target, bin/g_lift, bin/jnegative, bin/j26, bin/jextra |
| Raw minus G rank, with an extra term for the extended domain | j369_check, bin/j26plus, bin/j369, bin/j369_boundary, bin/jlink, bin/jlow, bin/jplus |
| k, support maxima, pencil bounds or ratio checks | c137_audit, g_groups, j1408, jbase, jexcess, jmargin, bin/jratio |
| k+r as a check on generic joint rows | gd_dual, gd_six_generic |
| Compact restriction of k | gd_defect, gd_verify_compact |

Further identifiable uses include the pencil and joint logs in jrepeat,
jface, jratio_face and phi_bounds, and the k+e baseline in
[JNORMAL](JNORMAL.md). [GD-HOOK](GD-HOOK.md) separately uses the correct
4224 + 1408 split. A citation, manifest link or source read is not a
replay of a downstream exclusion. The correction is to the prose; no
change to the inspected generator or archived data is indicated by
these checks. Dynamically named inputs and uninspected downstream
claims are outside this conclusion.

## SHA-256

Direct entries of g-low, gd-exact, gd-wave and mixed-low manifests
matched. The reader-set digest below hashes the concatenation of
`hex_sha256  relative_path` lines with two spaces and LF, in relative
path order, for the 27 named sources.

```text
74f9879ba8559bab37df6ff5d09ad5d9a226b54c0a3c4e5c8c7ef294adaae61e  reader set
10a5948c21a90c37d86c345254ef78b2ea24bd2d8f3ed84b1a6d50b5e10add4f  G-LOW.md
8a9c318982260b55fc7827c2e7f78e1601c0ceb2a8e179135e41e0490826e552  g_char.rs
fbe9fccefe2367ef23c66225526acc4e4b18eb113c966dcd2d1402cccc0b650e  g_char.txt
f376baa78ad6cb5524c52f9de6bc883f405f4fe881549aac1370de38d5198a7a  g-low.sha256
e24d223f1e36fc11904d564966b20f7dd843501ce56c6d65ad18b14911834b24  gd-exact.sha256
daa7a4244bd03b7c6be938952493f841b43e95cc2623ed9cf3ebf2123f93e0dc  gd-wave.sha256
ee8ecc5f7831d31334011e79985054b0a7ccad83869d6ff34e88a7033ad034ee  mixed-low.sha256
e74da807f0aa0dadcad5322d21957d5db2da3c7abaa20cef6dddb6d111f234e2  c137_audit.log
9f5aaaf525bb4419db7bba94efa3cbea02031dcb6ce5f847a6ed585a8717d9da  gd_six_generic.log
1ee9843d1390b5cd5a4e4ccef200847ad4baccc2273856810bf42661474e889f  one_flip.log
c97ba6d1e585f62039841480ca073284f7d7c6d542ab08d66356c88bd6564842  last63.log
1f339575c23bdb12bc2a06c87f4f21e293b11a544d5f097b5af710b57248b03d  ../../p05_117_transverse_restriction_20261212/regular/strict_parent/vertex.log
```
